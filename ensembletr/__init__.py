from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("EnsembleTR-SSC")
except PackageNotFoundError:
    __version__ = "unknown"
