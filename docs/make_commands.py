#!/usr/bin/env python3
"""Write the command reference (src/using/commands.md) from the help of gcompress itself.

Usage: make_commands.py path/to/gcompress > src/using/commands.md
"""
import re
import subprocess
import sys

GCOMPRESS = sys.argv[1]
GLOBAL = ('-t, --threads', '--max-memory', '-q, --quiet', '-h, --help', '-V, --version')


def help_of(*command):
    return subprocess.run([GCOMPRESS, *command, '--help'], check=True, capture_output=True, text=True).stdout


def sections(text):
    """The parts of a help text by their heading; what comes before the first is under ''."""
    parts, name = {'': []}, ''
    for line in text.splitlines():
        m = re.match(r'(Usage|Commands|Arguments|Options):(.*)$', line)
        if m:
            name = m[1]
            parts[name] = [m[2].strip()] if m[2].strip() else []
        else:
            parts[name].append(line)
    return parts


def entries(lines):
    """(term, description) of each argument, option or command."""
    out = []
    for line in lines:
        if not line.strip():
            continue
        m = re.match(r'\s{2,8}(-\S.*?|<.*?|\[.*?|[a-z]+)(?:\s{2,}(.*))?$', line)
        indent = len(line) - len(line.lstrip())
        if m and indent <= 6:
            out.append([m[1], [m[2]] if m[2] else []])
        else:
            out[-1][1].append(line.strip())
    return [(term, ' '.join(d)) for term, d in out]


def text_of(s):
    """Prose of the help as Markdown: nothing in it is meant as markup but `code`."""
    parts = re.split(r'(`[^`]*`)', s)
    return ''.join(p if p.startswith('`') else re.sub(r'([\\*_<>\[\]|~$])', r'\\\1', p) for p in parts)


def definitions(items):
    for term, description in items:
        print(f'`{term}`\n: {text_of(description) or "&nbsp;"}\n')


def command(*names, depth=2):
    parts = sections(help_of(*names))
    print('#' * depth, ' '.join(names), '\n')
    print(text_of(' '.join(x.strip() for x in parts[''] if x.strip())), '\n')
    subcommands = [t for t, _ in entries(parts.get('Commands', [])) if t != 'help']
    if subcommands:
        for s in subcommands:
            command(*names, s, depth=depth + 1)
        return
    print('```text\n' + '\n'.join(x for x in parts['Usage'] if x.strip()) + '\n```\n')
    definitions(entries(parts.get('Arguments', [])))
    definitions([e for e in entries(parts['Options']) if not e[0].startswith(GLOBAL)])


top = sections(help_of())
print('''# Command reference

<!-- Written by docs/make_commands.py from `gcompress --help`. Do not edit: run `make commands` in docs/. -->

Every command and option, as `gcompress COMMAND --help` prints them.

## Options of every command
''')
definitions([e for e in entries(top['Options']) if e[0].startswith(GLOBAL)])
for name, _ in entries(top['Commands']):
    if name != 'help':
        command(name)
