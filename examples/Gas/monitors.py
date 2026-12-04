"""Enable the Texas7k study monitors in a copy of the reusable case."""

import json
import sys
from pathlib import Path

MONITORS = {
    "Bus": ["Vm"],
    "Ggov1": ["pmech"],
    "Hygov": ["pmech"],
    "Tgov1": ["pmech"],
    "GasBus": ["p"],
    "GasBusInfinite": ["p"],
    "GasBranch": ["linepack"],
}

if __name__ == "__main__":
    source, output = map(Path, sys.argv[1:])
    case = json.loads(source.read_bytes())
    for component in case["buses"] + case["devices"]:
        component.pop("mon", None)
        if component["class"] in MONITORS:
            component["mon"] = MONITORS[component["class"]]
    with output.open("w") as stream:
        json.dump(case, stream, separators=(",", ":"))
        stream.write("\n")
