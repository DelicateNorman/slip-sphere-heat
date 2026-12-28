"""Build the exact unnormalized maximizers of the hemisphere functional in finite spaces."""

import json
from check import optimum


def make():
    result = []
    for n, value in [
        (2, "0.88300"),
        (4, "0.90277"),
        (8, "0.91073"),
        (16, "0.91343"),
        (32, "0.91423"),
        (50, "0.91440"),
        (96, "0.91450"),
    ]:
        result.append(
            {"weights": [str(optimum(k)) for k in range(2, n + 1, 2)], "above": value}
        )
    return result


if __name__ == "__main__":
    with open("profiles.json", "w") as f:
        json.dump(make(), f, indent=2)
        f.write("\n")
