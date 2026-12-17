"""Look of the browser window (2026-11-29, layout B): one pastel Nordic colour per job, headed groups, coloured widgets.

The same file lies in the CQ1 viewer, VisiView viewer and Zeiss LSM viewer (copies: a change here does not reach the
others). Colours are PALETTE_PLOT ("Nordic muted") of the manuscript_figure skill, copied. Data colours (channel chips,
mark yellow, cut lines on the image) are not set here.
"""
import tkinter as tk
from tkinter import ttk

INK = "#1b1f27"          # dark text on a pastel fill
SELECT = "#5e81ac"       # frost blue: selected line of the field list
HUE = {"Look": "#88c0d0",       # ice blue: dataset, fields, view, Z / time
       "Chan": "#a3be8c",       # sage: channels
       "Contrast": "#ebcb8b",   # sand: brightness and contrast
       "Enh": "#b48ead",        # mauve: image enhancement
       "Keep": "#d08770",       # terracotta: mark, crop, montage, export
       "Other": "#81a1c1"}      # steel: open elsewhere
HEAD_FONT = ("Segoe UI Semibold", 10)
LEFT_WIDTH = 200
RIGHT_WIDTH = 292


def _light(colour: str, part: float = 0.3) -> str:
    return "#%02x%02x%02x" % tuple(int(int(colour[i:i + 2], 16) * (1 - part) + 255 * part) for i in (1, 3, 5))


def add_styles(root: tk.Misc, theme: dict) -> None:
    """ttk styles of the main window, on top of the dark theme `theme` (keys bg, widget, hover, border, fg, muted).
    Per colour name X of HUE: X.TButton, X.TCheckbutton, X.TRadiobutton, X.Horizontal.TScale; plus Grey.TButton and the
    compact Slim.TEntry / Slim.TSpinbox / Slim.TCombobox."""
    s = ttk.Style(root)
    bg, widget, muted = theme["bg"], theme["widget"], theme["muted"]

    def button(name, fill, text, hover, font):
        st = f"{name}.TButton"
        edge = [("disabled", widget), ("pressed", hover), ("active", hover), ("!disabled", fill)]
        s.configure(st, background=fill, foreground=text, bordercolor=fill, lightcolor=fill, darkcolor=fill,
                    padding=(6, 1), font=font)
        s.map(st, background=edge, bordercolor=edge, lightcolor=edge, darkcolor=edge,
              foreground=[("disabled", muted), ("!disabled", text)])

    button("Grey", widget, theme["fg"], theme["hover"], ("Segoe UI", 10))
    for name, hue in HUE.items():
        button(name, hue, INK, _light(hue), HEAD_FONT)
        for kind in ("TCheckbutton", "TRadiobutton"):
            st = f"{name}.{kind}"
            s.configure(st, background=bg, foreground=theme["fg"], indicatorbackground=widget, indicatorforeground=INK,
                        upperbordercolor=theme["border"], lowerbordercolor=theme["border"], padding=(1, 1))
            s.map(st, background=[("active", bg)], foreground=[("disabled", muted), ("active", "#ffffff")],
                  indicatorbackground=[("disabled", bg), ("pressed", theme["hover"]), ("selected", hue), ("!selected", widget)],
                  indicatorforeground=[("selected", INK)])
        st = f"{name}.Horizontal.TScale"
        s.configure(st, background=hue, troughcolor=widget, bordercolor=theme["border"], lightcolor=hue, darkcolor=hue)
        s.map(st, background=[("active", _light(hue))], lightcolor=[("active", _light(hue))],
              darkcolor=[("active", _light(hue))])
    # the Load / Save buttons of the dialogs
    s.configure("Accent.TButton", background=HUE["Look"], foreground=INK)
    s.map("Accent.TButton", background=[("pressed", SELECT), ("active", _light(HUE["Look"]))],
          foreground=[("pressed", "#ffffff")])
    for kind in ("TEntry", "TSpinbox", "TCombobox"):
        s.configure(f"Slim.{kind}", padding=(4, 1))


def group(parent: tk.Misc, title: str, hue: str, theme: dict):
    """A bordered box with a pastel header strip. Returns (box, inner): place the box, put widgets into inner."""
    box = tk.Frame(parent, bg=theme["bg"], highlightthickness=1, highlightbackground=theme["border"],
                   highlightcolor=theme["border"])
    tk.Label(box, text=title, bg=HUE[hue], fg=INK, font=HEAD_FONT, anchor="w", padx=6, pady=0).pack(side="top", fill="x")
    inner = ttk.Frame(box, padding=(6, 3, 6, 4))
    inner.pack(side="top", fill="both", expand=True)
    return box, inner


def row(parent: tk.Misc, pady=1) -> ttk.Frame:
    """One line of widgets inside a group."""
    frame = ttk.Frame(parent)
    frame.pack(side="top", fill="x", pady=pady)
    return frame


def muted(parent: tk.Misc, text: str, padx=(0, 3), side="left") -> ttk.Label:
    label = ttk.Label(parent, text=text, style="Muted.TLabel")
    label.pack(side=side, padx=padx)
    return label


# ---------------------------------------------------------------- channel colour choices (2026-11-29)
# user: "add the figurecomposure colors ... and other frequently used colors (aesthetic) in IF images in manuscripts".
# The four figure stain colours were in the list already. The added tints are a free choice of bright colours that
# read on black (no published list behind the individual hex values). The merge hint is from the NEUBIAS training
# resources, "Multichannel images: color combinations".
MORE_COLOURS = [("gold", "#ffd11a"), ("soft yellow", "#ffe566"), ("vermillion", "#ff5a1f"), ("coral", "#ff6f61"),
                ("hot pink", "#ff3d9a"), ("orchid", "#e070ff"),
                ("azure", "#1e90ff"), ("sky blue", "#56b4e9"), ("soft blue", "#5c7cff"), ("violet", "#9b6bff"),
                ("turquoise", "#00d4c0"), ("spring green", "#2ee68a"), ("lime", "#a8ff1f")]
COLOUR_GROUPS = [
    ("figure", "Keep", ["figure orange (NFH)", "figure magenta (MBP)", "figure cyan (BCAS1)",
                               "figure blue (DAPI)"]),
    ("Classic", "Look", ["gray", "gray_r", "green", "magenta", "cyan", "yellow", "red", "blue"]),
    ("Warm", "Contrast", ["bop orange", "pipeline amber", "gold", "soft yellow", "vermillion", "coral", "hot pink",
                          "orchid"]),
    ("Cool", "Chan", ["bop blue", "bop purple", "azure", "sky blue", "soft blue", "violet", "turquoise", "spring green",
                      "lime", "pipeline blue"])]
MERGE_HINT = ("Colour-blind friendly merges (NEUBIAS): green + magenta, blue + yellow; three channels: "
              "magenta + yellow + cyan. Avoid red + green.")


def fill_palette(top: tk.Misc, colours: dict, theme: dict, swatch, choose, font) -> None:
    """Fill the colour popup `top`: one headed column per group, a click on a swatch or name calls choose(colour);
    last line 'custom...' (the system colour chooser). `colours` = {name: colour}; `swatch(label, colour, text=)` draws a
    chip. Names not in any group are listed under 'Other', so nothing can get lost."""
    grouped = [n for _t, _h, names in COLOUR_GROUPS for n in names]
    groups = list(COLOUR_GROUPS)
    rest = [n for n in colours if n not in grouped]
    if rest:
        groups.append(("Other", "Other", rest))
    longest = 0

    def entry(name, value, line, column, text=None):
        chip = tk.Label(top, width=2, bd=0, cursor="hand2", highlightthickness=1, highlightbackground=theme["border"])
        swatch(chip, value if value != "custom" else theme["widget"], text=text)
        chip.grid(row=line, column=column, padx=(10, 4), pady=2, sticky="w")
        label = tk.Label(top, text=name, bg=theme["panel"], fg=theme["fg"], font=font, anchor="w", cursor="hand2")
        label.grid(row=line, column=column + 1, padx=(0, 6), sticky="w")
        for widget in (chip, label):
            widget.bind("<Button-1>", lambda e, v=value: choose(v))

    for g, (title, hue, names) in enumerate(groups):
        shown = [n for n in names if n in colours]
        longest = max(longest, len(shown))
        tk.Label(top, text=title, bg=HUE[hue], fg=INK, font=HEAD_FONT, anchor="w", padx=6).grid(
            row=0, column=2 * g, columnspan=2, sticky="we", padx=(6, 0), pady=(6, 4))
        for i, name in enumerate(shown):
            entry(name, colours[name], i + 1, 2 * g)
    entry("custom...", "custom", longest + 1, 0, text="+")
    tk.Label(top, text=MERGE_HINT, bg=theme["panel"], fg=theme["muted"], font=("Segoe UI", 9), anchor="w",
             justify="left").grid(row=longest + 2, column=0, columnspan=2 * len(groups), sticky="w", padx=10, pady=(4, 8))


def place_popup(top: tk.Misc, below: tk.Misc) -> None:
    """Put the popup under the widget `below`, moved left / up as far as needed to stay on the screen (the colour chips are
    in the right column since layout B)."""
    top.update_idletasks()
    wide, high = top.winfo_reqwidth(), top.winfo_reqheight()
    x = min(below.winfo_rootx(), top.winfo_screenwidth() - wide - 12)
    y = below.winfo_rooty() + below.winfo_height() + 4
    if y + high > top.winfo_screenheight() - 48:
        y = top.winfo_screenheight() - high - 48
    top.geometry(f"+{max(0, x)}+{max(0, y)}")
