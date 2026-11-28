"""pytest helpers: import the scripts in bin/ (they are executables, not a package)."""
import importlib.util
import pathlib
import sys

BIN = pathlib.Path(__file__).resolve().parents[2] / "bin"


def load_bin(name):
    """Import bin/<name>.py as a module."""
    spec = importlib.util.spec_from_file_location(name, BIN / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module
