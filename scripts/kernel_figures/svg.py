"""Small standard-library SVG vocabulary for the kernel reference diagrams."""
from html import escape
import json
import math
import textwrap


def number(value):
    value = round(float(value), 4)
    return str(int(value)) if value.is_integer() else f"{value:.4f}".rstrip("0")


class SVG:
    def __init__(self, config, figure, metadata):
        self.width, self.height = config["canvas"]
        self.colors = config["palette"]
        self.labels = figure["labels"]
        self.parts = [
            '<?xml version="1.0" encoding="UTF-8"?>',
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.width}" height="{self.height}" viewBox="0 0 {self.width} {self.height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(figure["title"])}</title>',
            f'<desc id="desc">{escape(figure["description"])}</desc>',
            f'<metadata>{escape(json.dumps(metadata, sort_keys=True, separators=(",", ":")))}</metadata>',
            '<style>text{font-family:DejaVu Sans,Arial,sans-serif}path,line,rect,polygon,polyline,circle{vector-effect:non-scaling-stroke}</style>',
        ]
        self.rect(0, 0, self.width, self.height, "paper", stroke="none")
        self.text(40, 44, figure["title"], 26, weight=700)
        self.text(40, 75, figure["subtitle"], 18, color="muted")
        self.line(40, 92, self.width - 40, 92, "border", 1)
        self.text(40, self.height - 23, figure["scope"], 14, color="muted")

    def color(self, value):
        return self.colors.get(value, value)

    def add(self, tag, **attrs):
        content = " ".join(f'{key.replace("_", "-")}="{escape(str(value), quote=True)}"' for key, value in attrs.items() if value is not None)
        self.parts.append(f"<{tag} {content}/>")

    def text(self, x, y, value, size=19, color="ink", anchor="start", weight=400):
        self.parts.append(f'<text x="{number(x)}" y="{number(y)}" font-size="{size}" fill="{self.color(color)}" text-anchor="{anchor}" font-weight="{weight}">{escape(str(value))}</text>')

    def lines(self, x, y, values, size=18, color="ink", leading=27, anchor="start"):
        for index, value in enumerate(values):
            self.text(x, y + index * leading, value, size, color, anchor)

    def wrapped(self, x, y, value, width=35, size=18, color="ink"):
        self.lines(x, y, textwrap.wrap(value, width), size, color)

    def line(self, x0, y0, x1, y1, color="ink", width=2, dash=None):
        self.add("line", x1=number(x0), y1=number(y0), x2=number(x1), y2=number(y1), stroke=self.color(color), stroke_width=width, stroke_dasharray=dash)

    def rect(self, x, y, w, h, fill="paper", stroke="border", radius=0, width=1.5):
        self.add("rect", x=number(x), y=number(y), width=number(w), height=number(h), rx=radius, fill=self.color(fill), stroke=self.color(stroke), stroke_width=width)

    def circle(self, x, y, r=4, fill="orange", stroke="paper"):
        self.add("circle", cx=number(x), cy=number(y), r=number(r), fill=self.color(fill), stroke=self.color(stroke), stroke_width=1.5)

    def polygon(self, points, fill="blue_pale", stroke="ink", width=1.5, opacity=None):
        self.add("polygon", points=" ".join(f"{number(x)},{number(y)}" for x, y in points), fill=self.color(fill), stroke=self.color(stroke), stroke_width=width, fill_opacity=opacity)

    def polyline(self, points, color="ink", width=2, dash=None):
        self.add("polyline", points=" ".join(f"{number(x)},{number(y)}" for x, y in points), fill="none", stroke=self.color(color), stroke_width=width, stroke_dasharray=dash, stroke_linejoin="round")

    def path(self, data, fill="none", stroke="ink", width=2, dash=None):
        self.add("path", d=data, fill=self.color(fill), stroke=self.color(stroke), stroke_width=width, stroke_dasharray=dash, stroke_linejoin="round")

    def arrow(self, x0, y0, x1, y1, color="muted", width=2):
        self.line(x0, y0, x1, y1, color, width)
        angle = math.atan2(y1 - y0, x1 - x0)
        size = 9
        points = [(x1, y1)] + [(x1 - size * math.cos(angle + delta), y1 - size * math.sin(angle + delta)) for delta in [-0.5, 0.5]]
        self.polygon(points, color, color, 1)

    def panel(self, x, y, w, h, label=None):
        self.rect(x, y, w, h, "white", "border", 12)
        if label:
            self.text(x + 20, y + 32, label, 20, weight=700)

    def pill(self, x, y, value, color="blue", width=150):
        self.rect(x, y, width, 31, f"{color}_pale", "none", 15)
        self.text(x + width / 2, y + 21, value, 18, color, "middle", 700)

    def finish(self):
        return "\n".join(self.parts + ["</svg>", ""])


def transform(x, y, scale=1, flip_y=False):
    return lambda p: (x + scale * p[0], y + (-scale if flip_y else scale) * p[1])


def circle_arc(center, radius, start, end, samples=48):
    return [(center[0] + radius * math.cos(start + (end - start) * i / samples), center[1] + radius * math.sin(start + (end - start) * i / samples)) for i in range(samples + 1)]


def cube(svg, x, y, size, color="blue_pale", divisions=()):
    dx, dy = size * 0.32, -size * 0.23
    svg.polygon([(x, y), (x + dx, y + dy), (x + size + dx, y + dy), (x + size, y)], "white", "blue")
    svg.polygon([(x + size, y), (x + size + dx, y + dy), (x + size + dx, y + size + dy), (x + size, y + size)], color, "blue")
    svg.rect(x, y, size, size, color, "blue", width=2.2)
    for t in divisions:
        svg.line(x + t * size, y, x + t * size, y + size, "purple", 1.5)
        svg.line(x + t * size, y, x + t * size + dx, y + dy, "purple", 1.5)
    return x + size + dx, y + size
