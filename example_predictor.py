"""Minimal submission model. Add a geometry correction to this baseline."""


def predict(row):
    """Return the birth probability change at each width in row["widths"]."""
    return row["finite_cost"]
