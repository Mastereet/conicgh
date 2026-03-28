"""Minimal command-line entrypoint for repository smoke checks."""

from . import get_project_name


def main() -> None:
    """Print a short project summary."""
    print(
        f"{get_project_name()}: Gauss-Helmert concentric circle research workspace"
    )


if __name__ == "__main__":
    main()
