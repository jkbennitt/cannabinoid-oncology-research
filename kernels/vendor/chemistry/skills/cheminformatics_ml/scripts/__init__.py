# Modified from upstream Chemistry plugin 1.0.2; Apache-2.0 section 4(b) modification notice added.
import importlib.util, os, sys

_MODULE_CACHE = {}
_SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))


def __getattr__(name: str):
  if name in _MODULE_CACHE:
    return _MODULE_CACHE[name]
  for root, dirs, files in os.walk(_SCRIPTS_DIR):
    if f"{name}.py" in files:
      mod_path = os.path.join(root, f"{name}.py")
      spec = importlib.util.spec_from_file_location(f"scripts.{name}", mod_path)
      if spec and spec.loader:
        mod = importlib.util.module_from_spec(spec)
        sys.modules[f"scripts.{name}"] = mod
        spec.loader.exec_module(mod)
        _MODULE_CACHE[name] = mod
        return mod
  raise AttributeError(f"module scripts has no attribute {name}")
