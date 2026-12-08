# ATTENTION: this code is vibe-coded and not thoroughly tested.
"""Textual editor for `snakeconfig.yaml`."""

from __future__ import annotations

import copy
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml
from textual.app import App, ComposeResult
from textual.containers import Horizontal, VerticalScroll
from textual.widgets import Button, Input, Select, Static


BASE_DIR = Path(__file__).resolve().parent
CONFIG_PATH = BASE_DIR / "snakeconfig.yaml"
DEFAULT_CONFIG_PATH = BASE_DIR / "defaultconfig.yaml"
PIPELINES = ("star_umite", "salmon", "biscuit_methscan")
FORMATS = ("pattern", "direct")
BOOLEANS = ("true", "false")
SECTIONS = ("Core", "Reference", "Samples")


class FieldValidationError(Exception):
    """Raised when a single form field is invalid."""


@dataclass(frozen=True)
class FieldSpec:
    key: str
    label: str
    placeholder: str
    kind: str
    section: str
    # sample input format the field belongs to, None if it applies to both
    sample_format: str | None = None


FIELD_SPECS = (
    FieldSpec("dataset", "Dataset", "dataset name", "text", "Core"),
    FieldSpec("outdir", "Output directory", "/abs/output", "path", "Core"),
    FieldSpec("pipeline", "Pipeline", "", "choice", "Core"),
    FieldSpec("reference.genome", "Reference genome", "/abs/genome.fa", "existing_path", "Reference"),
    FieldSpec(
        "reference.transcriptome",
        "Reference transcriptome",
        "/abs/transcriptome.fa (salmon only)",
        "optional_existing_path",
        "Reference",
    ),
    FieldSpec("reference.genes", "Reference genes", "/abs/genes.gtf", "existing_path", "Reference"),
    FieldSpec("samples.format", "Input format", "", "choice", "Samples"),
    FieldSpec("samples.metadata", "Metadata files", "/abs/meta1.xls /abs/meta2.csv", "existing_path_list", "Samples"),
    FieldSpec("samples.sample_col", "Sample column", "", "optional_text", "Samples"),
    FieldSpec("samples.fqid_col", "FASTQ ID column", "", "optional_text", "Samples", "pattern"),
    FieldSpec(
        "samples.read1_pattern",
        "Read 1 patterns",
        "/abs/{fqid}/{fqid}_R1.fastq.gz",
        "path_list",
        "Samples",
        "pattern",
    ),
    FieldSpec(
        "samples.read2_pattern",
        "Read 2 patterns",
        "/abs/{fqid}/{fqid}_R2.fastq.gz",
        "path_list",
        "Samples",
        "pattern",
    ),
    FieldSpec("samples.read1_col", "Read 1 column", "column with read 1 paths", "text", "Samples", "direct"),
    FieldSpec("samples.read2_col", "Read 2 column", "column with read 2 paths", "text", "Samples", "direct"),
    FieldSpec("samples.include", "Include samples", "regexes, e.g. A.* B1", "regex_list", "Samples"),
    FieldSpec("samples.exclude", "Exclude samples", "regexes, e.g. neg_ctrl.*", "regex_list", "Samples"),
    FieldSpec("samples.skip_empty_reads", "Skip empty FASTQs", "", "choice", "Samples"),
)

CHOICES = {
    "pipeline": PIPELINES,
    "samples.format": FORMATS,
    "samples.skip_empty_reads": BOOLEANS,
}


def load_yaml(path: Path) -> tuple[dict[str, Any], str | None]:
    """Load a YAML mapping and return a warning message on failure."""
    if not path.exists():
        return {}, None

    try:
        with path.open("r", encoding="utf-8") as handle:
            data = yaml.safe_load(handle) or {}
    except yaml.YAMLError as exc:
        return {}, f"Could not parse {path.name}: {exc}"

    if not isinstance(data, dict):
        return {}, f"{path.name} is not a mapping; ignoring it."
    return data, None


def get_nested(mapping: dict[str, Any], dotted_key: str, default: str = "") -> str:
    """Return a nested value as a string for form prefill."""
    current: Any = mapping
    for part in dotted_key.split("."):
        if not isinstance(current, dict):
            return default
        current = current.get(part)
    if current is None:
        return default
    if isinstance(current, bool):
        return str(current).lower()
    if isinstance(current, list):
        return " ".join(str(item) for item in current)
    return str(current)


def build_nested_config(base: dict[str, Any], values: dict[str, Any]) -> dict[str, Any]:
    """Merge validated UI values into a config dict. Empty values are removed so that defaults apply."""
    config = copy.deepcopy(base)
    for key, value in values.items():
        section, _, entry = key.partition(".")
        if not entry:
            config[section] = value
            continue
        section_config = dict(config.get(section) or {})
        if value in ("", None):
            section_config.pop(entry, None)
        else:
            section_config[entry] = value
        config[section] = section_config
    return config


def split_space_separated(raw: str) -> list[str]:
    """Split a whitespace-separated field."""
    return raw.split()


def widget_id(config_key: str) -> str:
    """Convert a config key into a Textual-safe widget id."""
    return config_key.replace(".", "-")


def validate_required_text(value: str, label: str) -> str:
    if not value.strip():
        raise FieldValidationError(f"{label} is required.")
    return value.strip()


def validate_path(value: str, label: str, *, must_exist: bool) -> str:
    cleaned = validate_required_text(value, label)
    if not os.path.isabs(cleaned):
        raise FieldValidationError(f"{label} must be an absolute path.")
    if must_exist and not os.path.exists(cleaned):
        raise FieldValidationError(f"{label} does not exist: {cleaned}")
    return cleaned


def validate_path_list(value: str, label: str, *, must_exist: bool) -> str:
    paths = split_space_separated(value)
    if not paths:
        raise FieldValidationError(f"{label} cannot be empty.")
    for path in paths:
        if not os.path.isabs(path):
            raise FieldValidationError(f"{label} entries must be absolute paths: {path}")
        if must_exist and not os.path.exists(path):
            raise FieldValidationError(f"{label} path does not exist: {path}")
    return " ".join(paths)


def validate_regex_list(value: str, label: str) -> str:
    patterns = split_space_separated(value)
    for pattern in patterns:
        try:
            re.compile(pattern)
        except re.error as exc:
            raise FieldValidationError(f"{label} contains an invalid regular expression {pattern}: {exc}")
    return " ".join(patterns)


def validate_field(spec: FieldSpec, value: str) -> Any:
    """Validate one field according to its kind and return the value to write."""
    if spec.kind == "text":
        return validate_required_text(value, spec.label)
    if spec.kind == "optional_text":
        return value.strip()
    if spec.kind == "choice":
        if spec.key == "samples.skip_empty_reads":
            return value == "true"
        return value
    if spec.kind == "path":
        return validate_path(value, spec.label, must_exist=False)
    if spec.kind == "existing_path":
        return validate_path(value, spec.label, must_exist=True)
    if spec.kind == "optional_existing_path":
        return validate_path(value, spec.label, must_exist=True) if value.strip() else ""
    if spec.kind == "path_list":
        return validate_path_list(value, spec.label, must_exist=False)
    if spec.kind == "existing_path_list":
        return validate_path_list(value, spec.label, must_exist=True)
    if spec.kind == "regex_list":
        return validate_regex_list(value, spec.label)
    raise ValueError(f"Unknown field kind {spec.kind}.")


class ConfigEditor(App):
    """Textual editor for the pipeline config."""

    CSS = """
    Screen {
        align: center top;
    }

    #form {
        width: 100%;
        max-width: 120;
        padding: 1 2;
    }

    .section {
        margin-top: 1;
        text-style: bold;
    }

    .row {
        height: auto;
        margin-top: 1;
    }

    .field-label {
        width: 28;
        padding-top: 1;
    }

    Input, Select {
        width: 1fr;
    }

    #status {
        margin-top: 1;
        color: $text-muted;
    }

    #status.error {
        color: $error;
    }

    #buttons {
        dock: bottom;
        width: 100%;
        height: auto;
        padding: 1 2;
        background: $surface;
        content-align: center middle;
    }
    """

    def __init__(self) -> None:
        super().__init__()
        self.base_config, config_warning = load_yaml(CONFIG_PATH)
        self.default_config, default_warning = load_yaml(DEFAULT_CONFIG_PATH)
        self.load_warning = config_warning or default_warning
        self.inputs: dict[str, Any] = {}
        self.rows: dict[str, Horizontal] = {}
        self.status_widget: Static | None = None

    def make_input(self, spec: FieldSpec) -> Input | Select:
        """Create the widget of one field, prefilled from the user config."""
        value = get_nested(self.base_config, spec.key)
        default = get_nested(self.default_config, spec.key)
        if spec.kind == "choice":
            choices = CHOICES[spec.key]
            if value not in choices:
                value = default if default in choices else choices[0]
            return Select.from_values(choices, value=value, allow_blank=False, id=widget_id(spec.key))
        # entries left blank fall back to defaultconfig.yaml, so show the default as placeholder
        placeholder = f"default: {default}" if default else spec.placeholder
        return Input(value=value, placeholder=placeholder, id=widget_id(spec.key))

    def compose(self) -> ComposeResult:
        """Build the form from the schema."""
        with VerticalScroll(id="form"):
            yield Static("scNMT Pipeline Config Editor", classes="section")
            if self.load_warning:
                self.status_widget = Static(self.load_warning, id="status", classes="error")
            else:
                self.status_widget = Static(
                    "Edit values and confirm to write snakeconfig.yaml. "
                    "Separate multiple paths or regexes with spaces.",
                    id="status",
                )
            yield self.status_widget

            for section in SECTIONS:
                yield Static(section, classes="section")
                for spec in (item for item in FIELD_SPECS if item.section == section):
                    with Horizontal(classes="row") as row:
                        yield Static(spec.label, classes="field-label")
                        input_widget = self.make_input(spec)
                        self.inputs[spec.key] = input_widget
                        yield input_widget
                    self.rows[spec.key] = row

        with Horizontal(id="buttons"):
            yield Button("Cancel", id="cancel")
            yield Button("Confirm", id="confirm", variant="primary")

    def on_mount(self) -> None:
        """Focus the first input and show the fields of the selected input format."""
        self.inputs[FIELD_SPECS[0].key].focus()
        self.update_format_rows()

    def on_select_changed(self, event: Select.Changed) -> None:
        if event.select.id == widget_id("samples.format"):
            self.update_format_rows()

    def selected_format(self) -> str:
        return str(self.inputs["samples.format"].value)

    def is_active(self, spec: FieldSpec) -> bool:
        return spec.sample_format in (None, self.selected_format())

    def update_format_rows(self) -> None:
        """Hide the fields that do not apply to the selected input format."""
        for spec in FIELD_SPECS:
            self.rows[spec.key].display = self.is_active(spec)

    def on_button_pressed(self, event: Button.Pressed) -> None:
        """Handle Confirm and Cancel buttons."""
        button_id = event.button.id
        if button_id == "cancel":
            self.exit()
            return

        if button_id != "confirm":
            return

        try:
            cleaned = self.validate_inputs()
            new_config = build_nested_config(self.base_config, cleaned)
            with CONFIG_PATH.open("w", encoding="utf-8") as handle:
                yaml.safe_dump(new_config, handle, sort_keys=False)
            self.exit()
        except FieldValidationError as exc:
            self.set_status(str(exc), error=True)
        except OSError as exc:
            self.set_status(f"Failed to write snakeconfig.yaml: {exc}", error=True)

    def set_status(self, message: str, *, error: bool = False) -> None:
        """Show a message at the top of the form."""
        if self.status_widget is None:
            return
        self.status_widget.update(message)
        if error:
            self.status_widget.add_class("error")
        else:
            self.status_widget.remove_class("error")

    def validate_inputs(self) -> dict[str, Any]:
        """Validate fields and return cleaned values; entries of the other input format are removed."""
        cleaned: dict[str, Any] = {}
        for spec in FIELD_SPECS:
            if not self.is_active(spec):
                cleaned[spec.key] = ""
                continue
            value = str(self.inputs[spec.key].value)
            if spec.key == "reference.transcriptome" and cleaned["pipeline"] == "salmon":
                cleaned[spec.key] = validate_path(value, spec.label, must_exist=True)
            else:
                cleaned[spec.key] = validate_field(spec, value)
        return cleaned


def main() -> None:
    ConfigEditor().run()


if __name__ == "__main__":
    main()
