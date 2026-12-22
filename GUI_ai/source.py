'''
source.py: shows a source file of CoCoNuT with line numbers, at a given line: /source?file=<path>&line=<n>

The links in the GUI open this page. Only source files inside the repository are shown (core/links.py), and the login of
the GUI applies here too.
'''
import html
import os
import sys

import panel as pn
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import get_lexer_for_filename
from pygments.lexers.lisp import SchemeLexer
from pygments.lexers.special import TextLexer
from pygments.util import ClassNotFound

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import links  # noqa: E402

TEMPLATE = '''
{% extends base %}
{% block postamble %}
<style>
  body { font-family: sans-serif; margin: 0; }
  h1 { font-size: 16px; font-weight: 600; color: #fff; background: #2e7d32; margin: 0; padding: 12px 20px;
       position: fixed; top: 0; left: 0; right: 0; z-index: 1; }
  .code { font-size: 13px; line-height: 1.4; padding: 52px 20px 40vh; }
  .hll { background-color: #fff3bf; }
  {{ css }}
</style>
{% endblock %}
{% block contents %}
<h1>{{ name }}</h1>
<div class="code">{{ code }}</div>
<script>
  const line = document.getElementById("L-{{ line }}");
  if (line) line.scrollIntoView({block: "center"});
</script>
{% endblock %}
'''


def page(file, line):
    try:
        name, text = links.source(file)
        try:
            lexer = SchemeLexer() if name.endswith(".jou") else get_lexer_for_filename(name)
        except ClassNotFound:
            lexer = TextLexer()
        formatter = HtmlFormatter(linenos="inline", lineanchors="L", linespans="L", hl_lines=[line])
        code, css = highlight(text, lexer, formatter), formatter.get_style_defs(".highlight")
    except (ValueError, OSError) as e:
        name, code, css = "Not found", html.escape(str(e)), ""
    template = pn.Template(TEMPLATE)
    for key, value in (("name", html.escape(name)), ("code", code), ("css", css), ("line", line)):
        template.add_variable(key, value)
    template.title = os.path.basename(name)
    return template


if __name__.startswith("bokeh_app"):
    args = pn.state.session_args or {}
    number = args.get("line", [b"1"])[0].decode()
    page(args.get("file", [b""])[0].decode(), int(number) if number.isdigit() else 1).servable()
