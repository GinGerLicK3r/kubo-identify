"""Portable read-only entry point for the canonical two-band research program."""
import argparse
import json
from .evidence import summary, verify


def main():
    parser = argparse.ArgumentParser(description='Inspect or verify frozen two-band Q1 Kubo/geometry results.')
    parser.add_argument('command', choices=('summary','verify'))
    parser.add_argument('--root', help='Repository checkout containing workflow/outbox')
    args = parser.parse_args()
    try:
        result = (summary if args.command=='summary' else verify)(args.root)
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(1, f'Error: {exc}\n')
    print(json.dumps(result,indent=2,allow_nan=False))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
