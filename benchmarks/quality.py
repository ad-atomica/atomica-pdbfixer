"""Compare repair errors to measurements from the accepted revision."""


def check_error(metric, error, baseline, tolerance):
    """Both errors are relative to the same physical target. Smaller is better."""
    print(
        f"{metric} error {error:.6g} (baseline {baseline:g}, tolerance {tolerance:g})"
    )
    assert 0 <= error <= baseline + tolerance, (
        f"{metric} error {error:.6g} exceeds the reference {baseline:g} "
        f"plus tolerance {tolerance:g}, or is invalid"
    )
