# Configuration file for the Sphinx documentation builder.
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import tomllib

# The version is read from Cargo.toml, so the documentation always matches the crate.
cargo_toml = os.path.join(os.path.dirname(__file__), '..', '..', 'gcompress', 'Cargo.toml')
with open(cargo_toml, 'rb') as f:
    cargo = tomllib.load(f)['package']

project = 'gCompress'
author = 'Donovan Parks'
copyright = '2026, Donovan Parks'
release = version = cargo['version']

extensions = ['myst_parser', 'sphinx_copybutton']
source_suffix = {'.md': 'markdown'}
exclude_patterns = []
pygments_style = 'sphinx'

myst_enable_extensions = ['colon_fence', 'deflist']
myst_heading_anchors = 3

# Only what follows a prompt would be copied from blocks that show one; ours show none.
copybutton_prompt_text = ''

html_theme = 'sphinx_rtd_theme'
html_title = 'gCompress documentation'
html_theme_options = {
    'prev_next_buttons_location': 'bottom',
    'style_external_links': True,
    'collapse_navigation': False,
    'sticky_navigation': True,
    'navigation_depth': 3,
    'includehidden': True,
    'titles_only': True,
}
html_static_path = ['_static']
html_css_files = ['theme_overrides.css']
html_context = {
    'display_github': True,
    'github_user': 'cmc-aau',
    'github_repo': 'gCompress',
    'github_version': 'main/docs/src/',
}
html_baseurl = 'https://cmc-aau.github.io/gCompress/'
html_show_sourcelink = False
html_use_index = False
