"""Gene categories and colour palettes."""

# PHROG functional categories, in legend order
CATEGORIES = ["head and packaging", "connector", "tail", "DNA, RNA and nucleotide metabolism",
              "transcription regulation", "lysis", "integration and excision",
              "moron, auxiliary metabolic gene and host takeover", "other", "unknown function"]
LABELS = dict(zip(CATEGORIES, ["Head and packaging", "Connector", "Tail", "DNA, RNA and nucleotide metab.",
                               "Transcription regulation", "Lysis", "Integration and excision",
                               "Moron / host takeover", "Other function", "Hypothetical"]))

# cols follow CATEGORIES; highlight = highlighted genes; link = homology band colour ramp
PALETTES = {
    # muted blues with warm accents; the default
    "slate": dict(cols=["#5d7fa8", "#a9c0d8", "#2f4a6d", "#8a7bb0", "#d6b25e", "#7fa98a",
                        "#c79bb7", "#e3bfa4", "#a89a8a", "#ffffff"],
                  highlight="#c8102e", link=["#f4f6f9", "#7f9cc0"]),
    # Okabe & Ito (2008) colours, distinguishable with the common forms of colour blindness
    "okabe-ito": dict(cols=["#0072b2", "#56b4e9", "#00456b", "#cc79a7", "#f0e442", "#009e73",
                            "#d55e00", "#e69f00", "#999999", "#ffffff"],
                      highlight="#000000", link=["#f2f2f2", "#56b4e9"]),
    # earthy, low-saturation tones for print
    "earth": dict(cols=["#4e6e81", "#9bb4c0", "#2e4756", "#8c6d8a", "#d9a441", "#6b8f5e",
                        "#b5524b", "#e8c9a1", "#a39b8b", "#ffffff"],
                  highlight="#00897b", link=["#f5f2ec", "#a39b8b"]),
    # cherry blossom: petal pinks, plum, fresh leaves, branch brown; highlights in indigo (ai-iro)
    "sakura": dict(cols=["#e58fac", "#f8cdda", "#9c3d63", "#a491c4", "#f3d9a4", "#8fb996",
                         "#6b4f4f", "#c5ddb4", "#cbb7bd", "#ffffff"],
                   highlight="#264478", link=["#fdf0f4", "#e58fac"]),
    "purple": dict(cols=["#5b3f8c", "#9b84c4", "#35215e", "#b8a6d9", "#dcd0ee", "#8d84a3",
                         "#c9a3c9", "#ece2f2", "#a99cb5", "#ffffff"],
                   highlight="#d81b60", link=["#f7f4fb", "#b39ddb"]),
    "classic": dict(cols=["#1f77b4", "#aec7e8", "#17becf", "#9467bd", "#ff7f0e", "#2ca02c",
                          "#8c564b", "#e377c2", "#bcbd22", "#ffffff"],
                    highlight="#d62728", link=["#f2f2f2", "#7f7f7f"]),
}
DEFAULT_PALETTE = "slate"
PALETTE_ALIASES = {"nature": "slate"}          # earlier name, kept so old projects still open


def palette(name):
    return PALETTES.get(PALETTE_ALIASES.get(name, name), PALETTES[DEFAULT_PALETTE])


EXTRA = ["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3"]
GREY = "#d9d9d9"

# shading behind each mobile element, by kind; host genes outside elements
ELEMENT_COLOURS = {"provirus": "#f4e6d7", "virus": "#e3eaf3", "plasmid": "#dfeedd", "IS": "#f5e0e6",
                   "transposon": "#ebe1f2", "integron": "#f8efcf", "element": "#ececec"}
ELEMENT_LABELS = {"IS": "Insertion sequence"}
HOST_FILL, HOST_EDGE = "#f2f2f2", "#9a9a9a"
EDGE, INK, INK2 = "#1a1a1a", "#1a1a1a", "#555555"
