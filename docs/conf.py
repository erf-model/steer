# Sphinx configuration for the STEER documentation.
#
#     make -C docs html        (warnings are errors; see docs/Makefile)

project = "STEER"
author = "STEER contributors"
copyright = "2026, Alliance for Energy Innovation, LLC"

extensions = ["sphinx.ext.mathjax", "sphinx_copybutton", "sphinx_design"]
templates_path = []
exclude_patterns = ["_build"]

html_theme = "furo"
html_title = "STEER"
html_static_path = ["_static"]
html_css_files = ["steer.css"]
html_theme_options = {
    "light_css_variables": {"color-brand-primary": "#0b6e8a", "color-brand-content": "#0b6e8a"},
    "dark_css_variables": {"color-brand-primary": "#4fc3dc", "color-brand-content": "#4fc3dc"},
    "navigation_with_keys": True,
    "source_repository": "https://github.com/erf-model/steer/",
    "source_branch": "main",
    "source_directory": "docs/",
}

master_doc = "index"

# Labelled equations are numbered and can be cited with :eq:`label`.
numfig = True

# PDF (make -C docs latexpdf): xelatex, because the text carries Unicode
# (primes, Greek letters, dashes) that pdflatex refuses. Sphinx's default
# xelatex fonts (GNU FreeFont, by file name) come with TeX Live and, on
# Ubuntu, with fonts-freefont-otf.
latex_engine = "xelatex"
latex_documents = [(master_doc, "steer.tex", "STEER documentation", author, "manual")]
latex_elements = {
    "papersize": "letterpaper",
    "pointsize": "10pt",
}

# Link check: Wiley's article pages answer automated requests with 403, so a
# DOI that resolves there (e.g. 10.1029/2020MS002141 in buildings.rst) fails
# the check although the link works in a browser.
linkcheck_ignore = [
    r"https://doi\.org/10\.1029/.*",  # AGU DOIs resolve to Wiley
    r"https://agupubs\.onlinelibrary\.wiley\.com/.*",
    r"https://doi\.org/10\.1002/qj\..*",  # Royal Meteorological Society DOIs resolve to Wiley
    r"https://doi\.org/10\.1175/.*",  # AMS DOIs: journals.ametsoc.org answers the link checker with 405
    r"https://journals\.ametsoc\.org/.*",
]
