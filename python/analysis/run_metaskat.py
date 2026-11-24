#!/usr/bin/env python3
"""Official MetaSKAT summaries; independent of run_reference and secure analysis."""
import argparse
from pathlib import Path
from metaskat.pipeline import export, combine
from metaskat.runtime import run_r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    commands.add_parser('install'); commands.add_parser('check')
    smoke = commands.add_parser('smoke')
    smoke.add_argument('--out', type=Path, required=True)
    smoke.add_argument('--prepared', type=Path)
    e = commands.add_parser('export')
    e.add_argument('--config', type=Path, required=True)
    e.add_argument('--site', required=True)
    e.add_argument('--out', type=Path, required=True)
    for flag in ('ancestries', 'phenotypes'):
        e.add_argument('--'+flag, nargs='+')
    e.add_argument('--chromosomes', nargs='+', type=int)
    e.add_argument('--cutoffs', nargs='+', type=float)
    e.add_argument('--max-genes', type=int)
    e.add_argument('--dry-run', action='store_true', help='metadata-only MSSD size upper bounds')
    c = commands.add_parser('combine')
    c.add_argument('--inputs', type=Path, nargs=2, required=True, help='two extracted units directories')
    c.add_argument('--out', type=Path, required=True)
    c.add_argument('--model', choices=['Hom','Het'], default='Hom')
    args = vars(parser.parse_args()); command = args.pop('command')
    if command in ('install','check'):
        run_r(command)
    elif command == 'export':
        print(export(**args))
    elif command == 'combine':
        print(combine(**args))
    else:
        from metaskat.smoke import smoke
        smoke(**args)


if __name__ == '__main__':
    main()
