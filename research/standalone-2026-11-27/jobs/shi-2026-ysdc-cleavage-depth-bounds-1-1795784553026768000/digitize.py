"""Read Figure 2B using a visual trace and a separate pixel-intensity trace.

The pixel file is an unscaled RGB decode of sources/figure2.jpg.
On macOS regenerate with sips -s format bmp sources/figure2.jpg --out figure2.bmp.
"""
from hashlib import sha256
from pathlib import Path
import gzip
import struct
from statistics import median

ROOT = Path(__file__).resolve().parent
KEYS = ("Q12 Q", "R12 R", "RRRQ R", "RRRQ Q", "QQQR R", "QQQR Q")

def digitize():
    raw = gzip.decompress((ROOT / "pixels.bmp.gz").read_bytes())
    assert struct.unpack_from("<IiiHHI", raw, 14) == (40, 700, -736, 1, 24, 0)
    assert sha256((ROOT / "sources/figure2.jpg").read_bytes()).hexdigest() == (
        "c37d2a469fd7f057ab819651285bd6389cdd8489efb512f1c476ab35a26c7b28"
    )

    def rgb(x, y):
        offset = 54 + 2100 * y + 3 * x
        return raw[offset:offset+3][::-1]

    def light(x, y):
        return sum(rgb(x, y)) / 3

    def tick(y):
        rows = range(y-2, y+3)
        darkness = [sum(255-light(x, j) for x in (261, 262)) for j in rows]
        background = min(darkness)
        weights = [value-background for value in darkness]
        return sum(j*w for j,w in zip(rows, weights)) / sum(weights)

    def edges(x, lo, hi, residue):
        def chroma(y):
            def chroma_pixel(x):
                r, g, b = rgb(x, y)
                return (g if residue == "R" else b) - r
            return median(chroma_pixel(x+dx) for dx in (-4, -3, 2, 3))

        baseline = median(chroma(j) for j in range(lo-3, lo))
        plateau = median(chroma(j) for j in range(hi+1, hi+5))
        target = (baseline + plateau)/2
        upper = next(j for j in range(lo, hi+1) if chroma(j) >= target)
        mean = upper-1 + (target-chroma(upper-1))/(chroma(upper)-chroma(upper-1))
        # Cap is a narrow dark feature. Compare the center to its flanks
        # to avoid reading the bar's broad color edge as the cap.
        def contrast(j):
            return (light(x-4, j)+light(x+3, j)-light(x-1, j)-light(x, j))/2

        peak = max(range(lo, upper+1), key=contrast)
        left, center, right = (contrast(j) for j in (peak-1, peak, peak+1))
        cap = peak + (right-left)/(2*(2*center-left-right))
        return mean, cap

    windows = [(282, 90, 95), (298, 47, 51), (324, 47, 52),
               (334, 94, 99), (350, 79, 84), (360, 32, 37)]
    intensities = [edges(*window, name[-1]) for window, name in zip(windows, KEYS)]
    visual = [(93.5,92), (49.5,49), (50.5,49), (97,96), (82.5,81), (35.5,35)]
    return {
        "visual": ([111,76,41,6], dict(zip(KEYS, visual))),
        "intensity": ([tick(y) for y in [111,76,41,6]], dict(zip(KEYS, intensities))),
    }

if __name__ == "__main__":
    print(digitize())
