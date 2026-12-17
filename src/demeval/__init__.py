"""Reproducible accuracy evaluation of Google GEM-15 against USGS 3DEP lidar."""

__version__ = "0.1.0"

# Sent with every HTTP request; some federal servers refuse anonymous/default clients.
USER_AGENT = f"demeval/{__version__} (+https://github.com/culpepper-NWAGIS/gem15-3dep-eval)"
HTTP_HEADERS = {"User-Agent": USER_AGENT, "Accept": "application/json, */*"}
