'''
common.py: small pieces shared by the pages: texts, inputs, logs, graphs
'''
import html
import re

import numpy as np
import pandas as pd
import panel as pn
from bokeh.models import AdaptiveTicker, ColumnDataSource, HoverTool
from bokeh.plotting import figure
from markdown_it import MarkdownIt
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import get_lexer_by_name

from core import links

GREEN = "#4cae4f"                                         # header of the CoCoNuT website
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]     # fixed order
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
MARKS = {"ok": "\u2714", "warn": "\u26a0", "bad": "\u2716", "todo": "\u25cb", "busy": "\u25b6"}
LEVEL = {"error": "\u2716", "warning": "\u26a0", "ok": "\u2714"}


MATH = re.compile(r"\$\$(.+?)\$\$|\$([^$\n](?:[^$]*?[^$\s])?)\$", re.S)


def to_html(text):
    '''
    Markdown to HTML with equations for MathJax: $$...$$ on its own line, $...$ in the text. The equations are kept out
    of the Markdown parser, which would remove backslashes.
    '''
    math = []

    def hide(m):
        math.append("\\[{}\\]".format(m.group(1)) if m.group(1) else "\\({}\\)".format(m.group(2)))
        return "xMATH{}x".format(len(math) - 1)
    out = MarkdownIt("commonmark", {"html": True}).enable("table").render(MATH.sub(hide, text))
    return re.sub(r"xMATH(\d+)x", lambda m: html.escape(math[int(m.group(1))], quote=False), out)


TEXT_CSS = '''
:host > div > :first-child { margin-top: 0; }
:host > div > :last-child { margin-bottom: 0; }
h2, h3 { margin: 0; line-height: 1.3; }
'''
CHECKS_CSS = '''
ul { list-style: none; padding-left: 0; }
li { padding-left: 1.3em; text-indent: -1.3em; }
'''                                                   # the mark is the bullet; wrapped lines continue under the text


class Md(pn.pane.HTML):
    '''
    Text in Markdown with equations, the only kind of text on the pages: Panel's Markdown pane is indented and has more
    space around it. .text is the Markdown; show() changes it.
    '''

    def __init__(self, text="", css="", **kw):
        kw.setdefault("sizing_mode", "stretch_width")
        super().__init__(self._html(text), disable_math=False, stylesheets=[TEXT_CSS + css], **kw)
        self.text = text

    @staticmethod
    def _html(text):
        return to_html(text) or "<div></div>"               # an empty text does not reach the browser

    def show(self, text):
        self.text = text
        self.object = self._html(text)


def md(text, **kw):
    return Md(text, **kw)


def checks():
    '''The text for problem_text: a list of problems, each starting with its mark.'''
    return Md("", css=CHECKS_CSS)


class Code(pn.pane.HTML):
    '''Read-only text with coloured syntax.'''

    def __init__(self, language, height=300):
        super().__init__("", height=height, sizing_mode="stretch_width", margin=(5, 10),
                         styles={"overflow": "auto", "border": "1px solid " + GRID, "background": "#ffffff"})
        self.lexer = get_lexer_by_name(language)
        self.formatter = HtmlFormatter(noclasses=True, nobackground=True,
                                       prestyles="margin: 8px; font-size: 12px; line-height: 1.35")

    def show(self, text):
        self.object = highlight(text, self.lexer, self.formatter)


def heading(text):
    return md("### " + text, margin=(22, 10, 6, 10))


def explanation(name, title="Explanation, equations and CoCoNuT files"):
    '''Folded card with a help text.'''
    return pn.Card(md(links.help_text(name)), title="\u24d8  " + title, collapsed=True, sizing_mode="stretch_width",
                   header_background="#e8f3e9", margin=(5, 10))


def alert(text, kind="light"):
    return pn.pane.Alert(text, alert_type=kind, sizing_mode="stretch_width", margin=(5, 10))


def problem_text(problems, fine="No problems found."):
    if not problems:
        return LEVEL["ok"] + " " + fine
    return "\n".join("- {} {}".format(LEVEL[level], text) for level, text in problems)


def table(rows, **kw):
    df = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    return pn.pane.DataFrame(df, index=False, float_format=lambda v: "{:.6g}".format(v), margin=(5, 10), **kw)


def number(name, value, start=None, end=None, step=None, integer=False, **kw):
    '''Input for a number. Reals use a text format with 6 digits, so 1e-4 is not shown as 0.'''
    if integer:
        return pn.widgets.IntInput(name=name, value=int(value), start=start, end=end, step=step or 1, **kw)
    return pn.widgets.FloatInput(name=name, value=float(value), start=start, end=end, step=step or 0.1,
                                 format="0.[00000000]", **kw)


class Real(pn.widgets.TextInput):
    '''Input for a real number that keeps the notation of the user (1e-4); .number is None if it is not a number.'''

    def __init__(self, name, value, on_change=None, **kw):
        super().__init__(name=name, value="{:.10g}".format(value), **kw)
        self._good = self.value
        if on_change:
            self.param.watch(lambda e: self._changed(on_change), "value")

    @property
    def number(self):
        try:
            v = float(self.value.replace(",", "."))
            return v if np.isfinite(v) else None
        except ValueError:
            return None

    def _changed(self, on_change):
        if self.number is None:
            if pn.state.notifications is not None:
                pn.state.notifications.warning("{}: '{}' is not a number".format(self.name, self.value))
            self.value = self._good
        elif self.value != self._good:
            self._good = self.value
            on_change(self.number)


MENU = re.compile(r"\s*(>\s*)?$|(adjoint|define|display|exit|file|mesh)/?\s{4,}\S+\s+\S+$|mesh/\s+report/$")


def fluent_log(text):
    '''A Fluent log without the main menu, which Fluent prints for every empty line in the journal.'''
    out = []
    for line in text.splitlines():
        if MENU.match(line):
            line = ""
        if line or (out and out[-1]):
            out.append(line)
    return "\n".join(out)


ANSI = re.compile(r"\x1b\[[\d;]*[A-Za-z]")                # colours of a terminal, as in CoCoNuT's banner


class LogBox:
    '''The last lines of a log in a dark box; it shows the end after every update.'''
    HTML = ('<div style="height:{0}px;overflow-y:auto;overflow-x:hidden;display:flex;flex-direction:column-reverse;'
            'background:#1e1e1e;border-radius:4px;scrollbar-color:#666 #1e1e1e"><pre style="color:#dcdcdc;margin:8px;'
            'font-size:12px;line-height:1.35;white-space:pre-wrap;flex:none">{1}</pre></div>')

    def __init__(self, height=280):
        self.text, self.height = None, height
        self.pane = pn.pane.HTML("", sizing_mode="stretch_width", height=height, margin=(5, 10))

    def show(self, text):
        if text != self.text:
            self.text = text
            self.pane.object = self.HTML.format(self.height, html.escape(ANSI.sub("", text)) or "(no output yet)")


def chart(title, x_label, y_label, height=260, log=False):
    f = figure(title=title, height=height, sizing_mode="stretch_width", y_axis_type="log" if log else "linear",
               tools="pan,wheel_zoom,box_zoom,reset,save", background_fill_color="#ffffff")
    f.xaxis.axis_label, f.yaxis.axis_label = x_label, y_label
    f.toolbar.logo = None
    if x_label != "time (s)":
        f.xaxis.ticker = AdaptiveTicker(min_interval=1)     # steps and iterations: whole numbers
    f.title.text_color, f.title.text_font_size = INK, "14px"
    f.grid.grid_line_color, f.outline_line_color = GRID, None
    for axis in f.axis:
        axis.axis_line_color, axis.major_tick_line_color, axis.minor_tick_line_color = GRID, GRID, None
        axis.major_label_text_color = axis.axis_label_text_color = MUTED
        axis.axis_label_text_font_style = "normal"
    return f


class Lines:
    '''
    A line chart that is updated in place, so the zoom stays. Series keep their colour; a legend from two on.
    include: a y value that is always in the range (an invisible point at the first x), e.g. 1 for scaled residuals.
    '''

    def __init__(self, title, x_label, y_label, log=False, height=260, markers=False, include=None):
        self.x_label, self.markers, self.include = x_label, markers, include
        self.figure = chart(title, x_label, y_label, height, log)
        self.sources, self.order, self.marks = {}, [], None
        if include is not None:
            self.anchor = ColumnDataSource({"x": [], "y": []})
            self.figure.scatter("x", "y", source=self.anchor, alpha=0, size=1)
        self.pane = pn.pane.Bokeh(self.figure, sizing_mode="stretch_width", margin=(5, 10))

    def verticals(self, x, label, tips):
        '''Dashed vertical lines at x, which do not change the ranges; tips: the text of each line when hovered.'''
        data = {"x": list(x), "tip": list(tips)}
        if self.marks is None:
            self.marks = ColumnDataSource(data)
            lines = self.figure.vspan("x", source=self.marks, line_color=MUTED, line_dash="dashed", line_width=1,
                                      line_alpha=0.6, legend_label=label)
            self.figure.add_tools(HoverTool(renderers=[lines], toggleable=False, tooltips=[("", "@tip")]))
            self.figure.renderers.insert(0, self.figure.renderers.pop())        # behind the series
            self._legend()
        elif data != dict(self.marks.data):
            self.marks.data = data

    def show(self, data):
        '''data: {series: (x values, y values)}'''
        if self.include is not None:
            first = [x[0] for x, _ in data.values() if len(x)]
            self.anchor.data = {"x": [min(first)], "y": [self.include]} if first else {"x": [], "y": []}
        for name, (x, y) in data.items():
            values = {"x": list(x), "y": list(y)}
            if name not in self.sources:
                source = self.sources[name] = ColumnDataSource(values)
                color = SERIES[len(self.order) % len(SERIES)]
                self.order.append(name)
                line = self.figure.line("x", "y", source=source, line_width=2, color=color, legend_label=name)
                if self.markers:
                    self.figure.circle("x", "y", source=source, size=8, color=color, line_color="#ffffff",
                                       legend_label=name)
                self.figure.add_tools(HoverTool(renderers=[line], mode="vline" if len(self.order) == 1 else "mouse",
                                                toggleable=False,
                                                tooltips=[(self.x_label, "@x"), (name, "@y{0.0000e+0}")]))
                self._legend()
            elif len(self.sources[name].data["x"]) != len(values["x"]) or \
                    self.sources[name].data["y"][-1:] != values["y"][-1:]:
                self.sources[name].data = values
        for name in set(self.sources) - set(data):
            self.sources[name].data = {"x": [], "y": []}

    def _legend(self):
        legend = self.figure.legend[0]
        legend.visible = len(self.order) > 1
        if legend in self.figure.center:
            self.figure.center = [r for r in self.figure.center if r is not legend]
            legend.orientation, legend.click_policy = "horizontal", "hide"
            legend.label_text_font_size, legend.spacing, legend.border_line_color = "11px", 12, None
            legend.label_text_color = INK
            self.figure.add_layout(legend, "below")


def duration(seconds):
    if seconds is None:
        return "?"
    s = int(round(seconds))
    if s < 60:
        return "{} s".format(s) if s or seconds == 0 else "{:.1f} s".format(seconds)
    if s < 3600:
        return "{} min {:02d} s".format(s // 60, s % 60)
    return "{} h {:02d} min".format(s // 3600, s % 3600 // 60)


def size(n):
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if n < 1000 or unit == "TB":
            return "{:.3g} {}".format(n, unit)
        n /= 1000
