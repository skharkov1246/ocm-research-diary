"""Собирает два ZIP из коммита Git. Запускать из клона репозитория."""
import argparse
import fcntl
import hashlib
import os
import subprocess
import tempfile
import zipfile
from datetime import date, datetime, timezone
from pathlib import Path, PurePosixPath


MARKET = "routes/gtu/market"
PILOT = ("KV-3-operator.pdf", "KV-3-partner.pdf", "KV-3-site.xlsx")
SITE_PROFILE = ("hourly_site_template.csv", "hourly_site.md")
REPOSITORY = "https://github.com/skharkov1246/ocm-research-diary"
PT2_SHA = "2e762dd187f9fd779989a455c4e60d9538395aaef47fdbe5b2b0c378940bd75f"
SU2_SHA = "8891e3ab95052b7b64a29f769b52f115ab78e90697363fc53df2465a92ed43f9"
CACHES = {".git", ".env", ".venv", "venv", ".cache", "__pycache__", ".pytest_cache", ".ruff_cache", ".mypy_cache"}


def git(*args):
    return subprocess.check_output(["git", *args])


def read_market(commit):
    files = {}
    entries = git("ls-tree", "--full-tree", "-rz", commit, "--", MARKET).split(b"\0")
    for entry in filter(None, entries):
        header, name = entry.split(b"\t", 1)
        mode, kind, oid = header.split()
        path = PurePosixPath(name.decode())
        if CACHES.intersection(path.parts) or path.name.startswith(".env.") or path.suffix in (".pyc", ".pyo"):
            continue
        if mode not in (b"100644", b"100755") or kind != b"blob":
            raise ValueError(f"{path}: требуется обычный файл в дереве Git")
        files[str(path)] = git("cat-file", "blob", oid.decode())
    return files


def digest(data):
    return hashlib.sha256(data).hexdigest()


def make_zip(path, files):
    sums = "".join(f"{digest(data)}  {name}\n" for name, data in files.items()).encode()
    members = {**files, "SHA256SUMS": sums}
    with zipfile.ZipFile(path, "w") as archive:
        for name, data in members.items():
            info = zipfile.ZipInfo(name)  # фиксированная дата ZIP для воспроизводимости
            info.compress_type = zipfile.ZIP_STORED if name.endswith((".gz", ".xlsx")) else zipfile.ZIP_DEFLATED
            archive.writestr(info, data)
    with zipfile.ZipFile(path) as archive:
        if archive.namelist() != list(members) or archive.read("SHA256SUMS") != sums:
            raise ValueError(f"{path.name}: состав и контрольная ведомость расходятся")
        for name, data in files.items():
            if digest(archive.read(name)) != digest(data):
                raise ValueError(f"{path.name}: не совпал SHA256 {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--revision", default="HEAD")
    parser.add_argument("--date", type=date.fromisoformat, help="дата имён файлов, по умолчанию дата коммита по UTC")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--pt2-archive", type=Path, help="архив рассчитанных полей PT2")
    parser.add_argument("--su2-archive", type=Path, help="архив подготовленных входов SU2")
    parser.add_argument("--pt2-sha256", default=PT2_SHA, help="ожидаемый SHA256 входного архива PT2")
    parser.add_argument("--su2-sha256", default=SU2_SHA, help="ожидаемый SHA256 входного архива SU2")
    args = parser.parse_args()
    commit = git("rev-parse", "--verify", "--end-of-options", args.revision + "^{commit}").decode().strip()
    stamp = args.date or datetime.fromtimestamp(int(git("show", "-s", "--format=%ct", commit)), timezone.utc).date()
    market = read_market(commit)
    pilot = {name: market[f"{MARKET}/{name}"] for name in PILOT}
    for name in SITE_PROFILE:
        if f"{MARKET}/{name}" in market:
            pilot[name] = market[f"{MARKET}/{name}"]
    if f"{MARKET}/HANDOFF.md" not in market:
        parser.error("В ревизии нет HANDOFF.md")
    readme = (f"# KV-3 · Продолжение работы\n\nНачните с [{MARKET}/HANDOFF.md]({MARKET}/HANDOFF.md). "
              f"Для запуска расчётов используйте полный репозиторий в ревизии [{commit}]({REPOSITORY}/tree/{commit}).\n")
    for path, sha, label in ((args.pt2_archive, args.pt2_sha256, "Результаты статического расчёта PT2"),
                             (args.su2_archive, args.su2_sha256, "Входные сетки и постановки двух точек SU2. Результаты решения отсутствуют")):
        if path is None:
            continue
        name = f"fields/{path.name}"
        if name in market or any(c in path.name for c in "\r\n\\"):
            parser.error(f"Неоднозначное имя приложения: {path.name!r}")
        data = path.read_bytes()
        if digest(data) != sha.lower():
            parser.error(f"Не совпал ожидаемый SHA256 архива {path.name}")
        market[name] = data
        readme += f"\n{label} — {name}.\n"
    outputs = {f"KV-3-pilot-{stamp}.zip": pilot,
               f"KV-3-Claude-handoff-{stamp}.zip": {"README.md": readme.encode(), **market}}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_dir) as work:
        for name, files in outputs.items():
            make_zip(Path(work) / name, files)
        directory = os.open(args.output_dir, os.O_RDONLY)
        try:
            fcntl.flock(directory, fcntl.LOCK_EX)
            for name in outputs:
                os.replace(Path(work) / name, args.output_dir / name)
                print(args.output_dir / name)
        finally:
            os.close(directory)


if __name__ == "__main__":
    main()
