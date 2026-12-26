"""Sphinx settings for the English psiFinder guide."""
project = 'psiFinder'
copyright = '2022–2026, chenzhr23'
author = 'chenzhr23'
version = '1.0'
release = '1.0.0'
html_title = 'psiFinder v1.0.0 documentation'
html_short_title = 'psiFinder guide'
html_theme = 'basic'
html_theme_options = {'globaltoc_maxdepth': 1}
html_use_index = False
pygments_style = 'friendly'
html_static_path = ['_static']
html_css_files = ['custom.css']
html_sidebars = {'**': ['searchbox.html', 'globaltoc.html']}
source_suffix = '.rst'
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']
rst_prolog = """
.. role:: red
"""
