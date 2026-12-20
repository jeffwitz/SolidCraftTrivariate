"""Make the two GitHub gallery sheets from the manuscript PDFs (Poppler + Pillow)."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from PIL import Image, ImageOps

FIGURE = Path(__file__).resolve().parents[1] / "Figure"


def preview(first, name, directory):
    tiles = []
    for number in range(first, first + 4):
        (pdf,) = FIGURE.glob(f"{number:02}-*.pdf")
        target = directory / pdf.stem
        run(
            ["pdftoppm", "-scale-to", "940", "-singlefile", "-png", pdf, target],
            check=True,
        )
        with Image.open(target.with_suffix(".png")) as image:
            tiles.append(ImageOps.expand(image.convert("RGB"), 5, "#e1eaef"))
    heights = [max(x.height for x in tiles[i : i + 2]) for i in [0, 2]]
    sheet = Image.new("RGB", (2 * tiles[0].width, sum(heights)), "#e1eaef")
    for i, tile in enumerate(tiles):
        row, col = divmod(i, 2)
        dy = (heights[row] - tile.height) // 2
        sheet.paste(tile, (col * tile.width, row * heights[0] + dy))
    sheet.save(FIGURE / f"{name}.png")


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        preview(1, "construction", Path(tmp))
        preview(5, "analysis", Path(tmp))
