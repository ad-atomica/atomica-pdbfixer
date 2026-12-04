"""Compare repair errors to measurements from the accepted revision."""


def check_error(metric, error, reference, tolerance):
    """Both errors are relative to the same physical target. Smaller is better."""
    print(
        f"{metric} error {error:.6g} (reference {reference:g}, tolerance {tolerance:g})"
    )
    assert 0 <= error <= reference + tolerance, (
        f"{metric} error {error:.6g} exceeds the reference {reference:g} "
        f"plus tolerance {tolerance:g}, or is invalid"
    )
