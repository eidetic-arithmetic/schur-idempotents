"""Certificates for bands.tex. Run with Python 3.10+, NumPy and python-flint."""
import runs

SEVEN = [
    (0, 0, "1.2816112", "1.28199",  60, 14, 16, "1.0065"),
    (1, 2, "1.28199",   "1.282737", 58, 14, 16, "1.0068"),
    (2, 0, "1.282737",  "1.283172", 56, 16, 16, "1.0074"),
    (3, 0, "1.283172",  "1.283709", 56, 16, 14, "1.0078"),
]


NINE = [
    (0, 0, "1.2800636", "1.280303",  62, 12, 18, "1.0053"),
    (1, 2, "1.280303",  "1.280788",  62, 12, 18, "1.0055"),
    (2, 0, "1.280788",  "1.281059",  60, 12, 16, "1.0059"),
    (3, 0, "1.281059",  "1.2813882", 60, 12, 14, "1.0061"),
]


ELEVEN = [
    (0,  0, "1.2790083", "1.27916",    70, 10, 20, "1.00451"),
    (1,  1, "1.27916",   "1.27951",    66, 10, 20, "1.00464"),
    (2,  0, "1.27951",   "1.279694",   66, 10, 18, "1.0049"),
    (3,  0, "1.279694",  "1.279848",   66, 10, 16, "1.00505"),
    (5, -1, "1.279848",  "1.28006367", 66, 10, 14, "1.00516"),
]


def verify(q, rows, upper_left, lower_right, upper_right):
    """The periodic endpoints and every run test on the price ranges."""
    lower = (rows[0][2], lower_right)
    upper = (upper_left, upper_right)
    for a, b in zip(rows, rows[1:]):
        if a[3] != b[2]:
            raise ValueError("nonadjacent bands")
    runs.periodic(q, lower, upper, [(n, k, lo) for n, k, lo, *_ in rows[1:]])
    for row in rows:
        runs.rooted(q, *row)


if __name__ == "__main__":
    verify(7, SEVEN, "1.2840757", "1.28161126", "1.28407574")
    verify(9, NINE, "1.2816112", "1.28006367", "1.28161126")
    verify(11, ELEVEN, "1.2800636", "1.2790084", "1.28006367")
