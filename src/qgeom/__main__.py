"""Inspect saved evidence or run a small, explicit software example."""
import argparse
import json


def main(argv=None):
    parser = argparse.ArgumentParser(description='Quantum-geometric response discovery: examples and saved evidence.')
    commands = parser.add_subparsers(dest='command', required=True)
    for name in ('summary', 'verify'):
        command = commands.add_parser(name, help=f'{name.capitalize()} frozen Q1 evidence without refitting')
        command.add_argument('--root', help='Repository checkout containing workflow/outbox')
    demo = commands.add_parser('demo', help='Run small examples with explicit success checks')
    demo.add_argument('example', nargs='?', default='all', choices=('all', 'q1', 'dc', 'sparse', 'function', 'rational'))
    args = parser.parse_args(argv)
    try:
        if args.command == 'demo':
            from .demos import run_examples
            result = run_examples(args.example)
        else:
            from .evidence import summary, verify
            result = (summary if args.command == 'summary' else verify)(args.root)
    except (ValueError, OSError, KeyError, RuntimeError, ArithmeticError, ImportError) as exc:
        parser.exit(1, f'Error: {exc}\n')
    print(json.dumps(result,indent=2,allow_nan=False))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
