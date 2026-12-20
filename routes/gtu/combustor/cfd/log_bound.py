#!/usr/bin/env python3
"""Ограничитель журнала решателя калибровки v3 Sandia D (README камеры, «Проба 4», журнал): фильтр между reactingFoam и
файлом журнала. Числа счёта не меняет - решатель тот же, меняется только запись повторяющихся предупреждений.

Зачем: в пробе 3 (прогон 2810) журналы росли до 6,45 ГБ и 128,7 млн строк (R9), 5,48 ГБ (R8) - почти всё
блоки «--> FOAM Warning» о выходе T за таблицу коэффициентов поглощения P1 (absorptionCoeffs::checkT) и за пределы
janafThermo (log_stats.top_shapes итога пробы 3). Что они идут после срыва, согласуется с агрегатами (медиана строк
на шаг), по итерациям не считалось - первую итерацию пишет разбор пробы 4. Журнал такой длины сжимается и
разбирается десятки минут.

Правило: блок предупреждения - строка «--> FOAM Warning» и следующие строки того же ранга (префикс «[N] » или без него),
пока идут строки с отступом вида тела предупреждения (From, in file, using absorptionCoeffs, attempt to use janafThermo,
«a -> b;  T = x»); пустая строка того же ранга закрывает блок (входит в него); любая другая строка закрывает блок до
себя и пишется как есть - строки с отступом, которые читает разбор (Flow, Temperature, min/max(T), min(T) fieldMinMax),
в блок не попадают. Вид блока - по тексту:
absorption (absorptionCoeffs), janaf (janafThermo), other (прочие - не трогаются никогда). На каждом шаге времени (строка
«Time = ...» без префикса) первые --keep блоков каждого вида (absorption, janaf) пишутся как есть (ворота G4 разбора
видят предупреждение на той же итерации), остальные считаются и не пишутся; перед следующей строкой «Time = » и в
конце журнала - одна строка сводки шага:
  [log_bound] suppressed time=<шаг> absorption=<N> janaf=<M> kept=<K>
(не начинается с «Time = », не содержит имени janafThermo - разбор её не путает с предупреждением). Итог - JSON
--stats (по видам: всего блоков, записано, снято, строк снято; шагов со снятием; первый шаг со снятием).

Ошибка внутри фильтра не останавливает решатель: остаток потока копируется как есть (сырой режим), причина - в --stats
(raw_fallback). Без --keep (или --keep 0) пишется всё (сводки нет) - проверка, что путь фильтра не теряет строк.

  reactingFoam ... 2>&1 | python3 -u log_bound.py --keep 1 --stats log.reactingFoam.bound.json > log.reactingFoam
"""
from __future__ import annotations

import argparse
import json
import re
import signal
import sys

SCHEMA = "log_bound/1"
RE_PREFIX = re.compile(rb"^(\[\d+\]) ?")
RE_TIME = re.compile(rb"^Time = (\d+(?:\.\d+)?)\s*$")
RE_WARN = re.compile(rb"^--> FOAM Warning\b")
RE_BODY = re.compile(rb"^[ \t]+(?:From\b|in file\b|using absorptionCoeffs\b|attempt to use janafThermo\b|"
                     rb"[-+0-9.eE]+ -> [-+0-9.eE]+;\s+T = )")
KINDS = (("absorption", b"absorptionCoeffs"), ("janaf", b"janafThermo"))
BOUNDED = tuple(k for k, _ in KINDS)
MARK = "[log_bound]"


def _kind(block: list) -> str:
    text = b"".join(block)
    for k, key in KINDS:
        if key in text:
            return k
    return "other"


class Bound:
    """потоковый ограничитель: feed(строка байтами) -> записанные строки; finish() -> хвост"""

    def __init__(self, keep: int, out):
        self.keep, self.out = keep, out
        self.open: dict = {}                 # ранг (b"[3]" или None) -> строки блока
        self.step = None                     # текущий шаг (строка времени без «Time = »)
        self.step_kept = {k: 0 for k in BOUNDED}
        self.step_drop = {k: 0 for k in BOUNDED}
        self.stats = dict(schema=SCHEMA, keep_per_step=keep, lines_in=0, lines_out=0,
                          kinds={k: dict(blocks=0, kept=0, dropped=0, dropped_lines=0) for k in BOUNDED + ("other",)},
                          steps_with_drop=0, first_drop_time=None, max_dropped_per_step=0, raw_fallback=None)

    def _w(self, ln: bytes):
        self.out.write(ln)
        self.stats["lines_out"] += 1

    def _close(self, rank):
        block = self.open.pop(rank)
        k = _kind(block)
        st = self.stats["kinds"][k]
        st["blocks"] += 1
        if k == "other" or self.keep <= 0 or self.step_kept[k] < self.keep:
            if k != "other":
                self.step_kept[k] += 1
            st["kept"] += 1
            for ln in block:
                self._w(ln)
        else:
            self.step_drop[k] += 1
            st["dropped"] += 1
            st["dropped_lines"] += len(block)

    def _summary(self):
        n = sum(self.step_drop.values())
        if n:
            self.stats["steps_with_drop"] += 1
            if self.stats["first_drop_time"] is None:
                self.stats["first_drop_time"] = self.step
            self.stats["max_dropped_per_step"] = max(self.stats["max_dropped_per_step"], n)
            t = self.step if self.step is not None else "start"
            self._w((f"{MARK} suppressed time={t} " + " ".join(f"{k}={self.step_drop[k]}" for k in BOUNDED)
                     + f" kept={sum(self.step_kept.values())}\n").encode())
        self.step_kept = {k: 0 for k in BOUNDED}
        self.step_drop = {k: 0 for k in BOUNDED}

    def feed(self, ln: bytes):
        self.stats["lines_in"] += 1
        if self.keep <= 0:
            self._w(ln)
            return
        m = RE_PREFIX.match(ln)
        rank = m.group(1) if m else None
        body = ln[m.end():] if m else ln
        if rank in self.open:
            if RE_BODY.match(body):
                self.open[rank].append(ln)
                return
            if not body.strip():
                self.open[rank].append(ln)
                self._close(rank)
                return
            self._close(rank)                # строка без отступа того же ранга - блок кончился до неё
        if RE_WARN.match(body):
            self.open[rank] = [ln]
            return
        mt = RE_TIME.match(ln) if rank is None else None
        if mt:
            for r in list(self.open):        # блоки, не закрытые к новому шагу, - в прежний шаг
                self._close(r)
            self._summary()
            self.step = mt.group(1).decode()
        self._w(ln)

    def finish(self):
        for r in list(self.open):
            self._close(r)
        self._summary()


def run(inp, out, keep: int, stats_path: str | None) -> int:
    b = Bound(keep, out)

    def dump():
        if stats_path:
            try:
                with open(stats_path, "w", encoding="utf-8") as f:
                    json.dump(b.stats, f, ensure_ascii=False, indent=1)
            except OSError:
                pass

    def on_term(signum, frame):      # сторож или срок: записанное - в файле, итог - в --stats
        try:
            out.flush()
        finally:
            dump()
            sys.exit(128 + signum)
    signal.signal(signal.SIGTERM, on_term)
    ln = b""
    try:
        for ln in inp:
            b.feed(ln)
            if RE_TIME.match(ln):
                out.flush()
        b.finish()
    except Exception as e:           # noqa: BLE001 - фильтр не должен ронять решатель: дальше - как есть
        b.stats["raw_fallback"] = f"{type(e).__name__}: {e}"
        for r, block in list(b.open.items()):
            for x in block:
                out.write(x)
        b.open.clear()
        out.write(ln)                # строка, на которой сбой (могла не попасть в файл; повтор лучше потери)
        for x in inp:
            out.write(x)
    out.flush()
    dump()
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--keep", type=int, default=1, help="блоков каждого вида на шаг, записанных как есть (0 - всё)")
    ap.add_argument("--stats", help="куда писать итог JSON")
    a = ap.parse_args(argv)
    if a.keep < 0:
        ap.error("--keep >= 0")
    return run(sys.stdin.buffer, sys.stdout.buffer, a.keep, a.stats)


if __name__ == "__main__":
    sys.exit(main())
