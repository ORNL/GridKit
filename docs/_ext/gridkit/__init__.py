"""GridKit data for the documentation."""

import json
import subprocess
import tempfile
from pathlib import Path

import jinja2
from sphinx.util.docutils import SphinxDirective

ROOT = Path(__file__).resolve().parents[3]

# Model family and the program that prints its component manifests
FAMILIES = {"PhasorDynamics": Path(__file__).with_name("phasor_dynamics.cpp")}

TEMPLATES = jinja2.Environment(
    loader=jinja2.FileSystemLoader(Path(__file__).with_name("templates")),
    trim_blocks=True,
    lstrip_blocks=True,
    undefined=jinja2.StrictUndefined,
)


def read_manifests(source, build_dir):
    program = Path(build_dir) / source.stem
    subprocess.run(
        [
            "c++",
            "-std=c++20",
            f"-I{ROOT}",
            f"-I{ROOT / 'third-party/magic-enum/include'}",
            f"-I{ROOT / 'third-party/nlohmann-json/include'}",
            source,
            "-o",
            program,
        ],
        check=True,
    )
    output = subprocess.run([program], check=True, capture_output=True, text=True)
    return {manifest["class"]: manifest for manifest in json.loads(output.stdout)}


def read_components(app, config):
    with tempfile.TemporaryDirectory() as build_dir:
        config.gridkit_components = {
            family: read_manifests(source, build_dir)
            for family, source in FAMILIES.items()
        }


class GridKitComponent(SphinxDirective):
    """Renders the content as a Jinja template over a family's components and parses it as Markdown.

    The template sees `components` and, when a class is given, `component`.
    """

    required_arguments = 1
    optional_arguments = 1
    has_content = True

    def run(self):
        family, *name = self.arguments
        try:
            components = self.config.gridkit_components[family]
            context = {"components": list(components.values())}
            if name:
                context["component"] = components[name[0]]
            text = TEMPLATES.from_string("\n".join(self.content)).render(context)
        except (KeyError, jinja2.TemplateError) as error:
            raise self.error(f"gridkit_component {' '.join(self.arguments)}: {error}") from None
        return self.parse_text_to_nodes(text)


def setup(app):
    app.add_config_value("gridkit_components", {}, "env")
    app.connect("config-inited", read_components)
    app.add_directive("gridkit_component", GridKitComponent)
    return {"parallel_read_safe": True}
