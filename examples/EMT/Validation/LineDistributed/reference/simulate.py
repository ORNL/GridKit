"""Run copies of the PSCAD projects with a single Windows PSCAD session."""

import argparse
from pathlib import Path
import shutil
import tempfile

from gridparse.tools.pscad import Pscad
from gridparse.tools.pscad.run import finished

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[3]
OUTPUT = ROOT / "build" / HERE.relative_to(ROOT) / "pscad"


def simulate(session, path, work=None):
    out = OUTPUT / path.stem
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work, prefix="GK_") as tmp:
        project = Path(tmp) / path.name
        shutil.copyfile(path, project)
        for data in path.parent.glob(path.stem + ".*.yz"):
            shutil.copyfile(data, project.with_name(data.name))
        with session.opened(project) as native:
            folder = Path(native.temp_folder)
            try:
                output, warnings = finished(native, path.name)
                (out / "run.log").write_text("\n".join(warnings + [output]), encoding="utf-8")
                shutil.copyfile(folder / project.with_suffix(".psout").name, out / project.with_suffix(".psout").name)
                print(path.stem, len(warnings), "warnings", flush=True)
            finally:
                (out / "messages.log").write_text("\n".join(
                    f"{m.status} {m.text}" for m in native.messages()), encoding="utf-8")
                for suffix in ("*.out", "*.log", "Main.dta", "Main.f"):
                    for file in folder.glob(suffix):
                        shutil.copyfile(file, out / file.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projects", nargs="*", help="Project stems (default all)")
    parser.add_argument("--work", type=Path, help="Parent directory for temporary Windows builds")
    args = parser.parse_args()
    paths = {p.stem: p for p in sorted(HERE.glob("*/reference/*.pscx"))}
    with Pscad().session() as session:
        for name in args.projects or paths:
            simulate(session, paths[name], args.work)


if __name__ == "__main__":
    main()
