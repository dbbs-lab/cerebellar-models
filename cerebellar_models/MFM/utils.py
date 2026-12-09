"""Shared utilities for the MFM pipeline: bsb config/scaffold loading, path resolution
(config.json), and plot colours.

PATHS -- ``cfg`` resolves **any** path declared in ``config.json`` to an absolute path, so
scripts never hardcode locations (not specific to the repo-root files). A path is
interpreted relative to the directory that contains config.json (``MFM_pipeline/``), so it
can point anywhere: the repo root (via ``../``), inside ``MFM_pipeline/``, or an absolute
path (returned unchanged). config.json is located by: 1) ``$MFM_CONFIG``; else 2) walking
up from the cwd checking ``<dir>/config.json`` and ``<dir>/MFM_pipeline/config.json``; else
3) the same walk from this package file.

    from cerebellar_models.MFM.utils import cfg
    cfg.scaffold / cfg.tf_dict / cfg.circuit("Z-") / cfg.snn_dir("Z+")   # named helpers
    cfg.path("scaffold")            # generic: any top-level key
    cfg.path("circuit.Z-")          # nested key via a dotted path
    cfg.path("snn_dir", mz="Z+")    # {..} placeholders via keyword args
    cfg.root                        # dir containing config.json

COLOURS -- single source of truth for plot colours; a cell/population always has the same
colour. Purkinje depends on the microzone: Z- green, Z+ orange.

    from cerebellar_models.MFM.utils import CELL_COLORS, cell_color, pop_colors
"""

import contextlib
import json
import os


# --------------------------------------------------------------------------- #
# bsb config/scaffold loading                                                  #
# --------------------------------------------------------------------------- #
def build_models_root():
    """Repo root the config's relative component path is anchored to.

    The circuit yaml (and the copy of the config stored inside the hdf5) reference the
    build-models component by a path relative to the repo root, e.g.
    ``components: - module: cerebellar_models/nest_models/build_models.py``. That root is the
    directory that contains the ``cerebellar_models`` package.
    """
    import cerebellar_models

    return os.path.dirname(os.path.dirname(os.path.abspath(cerebellar_models.__file__)))


@contextlib.contextmanager
def build_models_cwd():
    """Temporarily run inside the repo root so a bsb config bootstraps from any directory.

    bsb resolves the ``module``/``root`` paths of a config against the *current working
    directory*, so a script launched from another folder (e.g. ``2_numerical_TFs/``) fails to
    bootstrap the build-models component -- both when parsing the yaml and when reading the
    config stored inside the hdf5 (``from_storage``). This context manager chdir's to the repo
    root for the load and restores the previous cwd afterwards, adapting the dependency each
    time without editing the yaml or the hdf5. Pass *absolute* paths to the loaders so they
    stay valid after the chdir.
    """
    prev = os.getcwd()
    os.chdir(build_models_root())
    try:
        yield
    finally:
        os.chdir(prev)


# --------------------------------------------------------------------------- #
# Paths (config.json resolver)                                                 #
# --------------------------------------------------------------------------- #
_CONFIG_NAME = "config.json"


def _walk_up_for(name, start):
    d = os.path.abspath(start)
    while True:
        for cand in (os.path.join(d, name), os.path.join(d, "MFM_pipeline", name)):
            if os.path.exists(cand):
                return cand
        parent = os.path.dirname(d)
        if parent == d:
            return None
        d = parent


def _find_config():
    env = os.environ.get("MFM_CONFIG")
    if env:
        return os.path.abspath(env)
    for start in (os.getcwd(), os.path.dirname(os.path.abspath(__file__))):
        found = _walk_up_for(_CONFIG_NAME, start)
        if found:
            return found
    raise FileNotFoundError(
        f"{_CONFIG_NAME} not found (searched $MFM_CONFIG, then upward from cwd and the package)"
    )


class _Config:
    """Lazy, cached accessor for the paths in config.json."""

    def __init__(self):
        self._data = None
        self._root = None

    def _load(self):
        if self._data is None:
            path = _find_config()
            self._root = os.path.dirname(path)
            with open(path) as f:
                self._data = json.load(f)
        return self._data

    def _resolve(self, rel):
        self._load()
        return rel if os.path.isabs(rel) else os.path.normpath(os.path.join(self._root, rel))

    def path(self, key, **fmt):
        """Resolve ANY config.json entry to an absolute path. ``key`` may be a dotted
        path into nested dicts (e.g. ``"circuit.Z-"``); ``**fmt`` fills ``{..}``
        placeholders in the value (e.g. ``cfg.path("snn_dir", mz="Z+")``)."""
        val = self._load()
        for part in key.split("."):
            val = val[part]
        return self._resolve(val.format(**fmt) if fmt else val)

    @property
    def root(self):
        self._load()
        return self._root

    # named convenience helpers (thin wrappers over path())
    @property
    def scaffold(self):
        return self.path("scaffold")

    @property
    def tf_dict(self):
        return self.path("tf_dict")

    def circuit(self, microzone):
        return self.path(f"circuit.{microzone}")

    def snn_dir(self, microzone):
        return self.path("snn_dir", mz=microzone)


cfg = _Config()


# --------------------------------------------------------------------------- #
# Colours (single shared source)                                               #
# --------------------------------------------------------------------------- #
# canonical RGB per cell type
CELL_COLORS = {
    "granule_cell": (0.70, 0.15, 0.15),  # red
    "golgi_cell": (0.00, 0.45, 0.70),  # blue
    "purkinje_cell": (0.275, 0.800, 0.275),  # green (generic PC)
    "purkinje_cell_Z-": (0.275, 0.800, 0.275),  # green
    "purkinje_cell_Z+": (0.9412, 0.5686, 0.1686),  # orange (#f0912b)
    "basket_cell": (1.00, 0.647, 0.00),
    "stellate_cell": (1.00, 0.84, 0.00),
    "MLI": (1.00, 0.7435, 0.00),  # yellow
    "mossy": (1.00, 0.00, 1.00),  # fuchsia (mossy drive)
}

DEFAULT_COLOR = (0.275, 0.800, 0.275)


def cell_color(name):
    """Colour for a cell-type key (falls back to the default green)."""
    return CELL_COLORS.get(name, DEFAULT_COLOR)


def pop_colors(microzone="Z-"):
    """MFM population label -> colour. PC follows the microzone (Z- green / Z+ orange)."""
    pc = "purkinje_cell_Z+" if microzone == "Z+" else "purkinje_cell_Z-"
    return {
        "GrC": CELL_COLORS["granule_cell"],
        "GoC": CELL_COLORS["golgi_cell"],
        "MLI": CELL_COLORS["MLI"],
        "PC": CELL_COLORS[pc],
    }
