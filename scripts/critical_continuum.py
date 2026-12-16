"""Parameter-free Dirichlet continuum prediction for the critical short-time slope."""
import csv
from pathlib import Path

import numpy as np
from scipy.special import polygamma, roots_legendre, zeta


def defect_gradient_norm_squared(order):
    # Gauss integration on each unit square avoids crossing a block boundary.
    nodes, weights = roots_legendre(order)
    unit_nodes, weights = (nodes + 1) / 2, weights / 2
    total = 0.
    for cell_x in range(3):
        for cell_y in range(3):
            x, y = cell_x + unit_nodes[:, None], cell_y + unit_nodes[None, :]
            derivative = np.zeros((order, order))
            direct = 0
            boundary = np.zeros(4)
            for left, right, sign in [(0, 3, 1), (0, 2, -1), (1, 3, -1), (1, 2, 1)]:
                if not (left <= cell_x < right and left <= cell_y < right):
                    continue
                period = 2 * (right - left)
                diff = (x - y) / period
                reflected = (x + y - 2 * left) / period
                # The trigamma sums omit the direct image and the nearest
                # reflected image at either boundary. Collect those separately.
                derivative += sign * (
                    polygamma(1, 1 + diff) - polygamma(1, 1 - diff)
                    + polygamma(1, 1 + reflected) - polygamma(1, 2 - reflected)
                ) / period**2
                direct += sign
                boundary[left] += sign
                boundary[right] -= sign
            if direct:
                derivative += direct * np.sign(x - y) / (x - y)**2
            for endpoint, weight in enumerate(boundary):
                if weight:
                    derivative += weight / (x + y - 2 * endpoint)**2
            total += weights @ (derivative**2) @ weights
    return total


def main():
    path = Path(__file__).resolve().parents[1] / "data/newsom_levin/critical_continuum.csv"
    with path.open("w") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(["gauss_order", "gradient_norm_sq", "scaled_slope", "slope_over_sqrt_eta"])
        for order in [8, 12, 16, 24, 40, 64]:
            norm_sq = defect_gradient_norm_squared(order)
            scaled_slope = np.sqrt(norm_sq) / 2
            out.writerow([order, norm_sq, scaled_slope, scaled_slope / np.sqrt(11*zeta(3)/144)])


if __name__ == "__main__":
    main()
