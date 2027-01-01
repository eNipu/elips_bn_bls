#!/usr/bin/env python3
"""Doxygen input filter: turn GitHub math in Markdown into Doxygen formulas.

GitHub and Doxygen mark math differently, and Doxygen does not know GitHub's
forms: it prints the TeX as text. The Markdown files are written for GitHub, so
Doxyfile_101 runs each one through this filter (FILTER_PATTERNS) and the files
themselves stay as they are.

    $`x_1`$ and $x$          ->  \\f$x_1\\f$
    ```math ... ```          ->  \\f[ ... \\f]
    **bold $x$**             ->  <b>bold \\f$x\\f$</b>

Bold text is converted because Doxygen does not accept ** next to a formula or a
dash, and would print the asterisks.

A heading that holds math also gets an explicit id, the one GitHub gives it.
Doxygen would otherwise build the id from the converted text, and links to the
heading would not find it.

Code spans and other fenced blocks are left alone. Every line stays on its own
line, because Doxygen's warnings and anchors count lines.

    python3 tools/doxygen/github_math.py FILE.md     # writes the result to stdout
"""
import re
import sys

FENCE = re.compile(r'^([\s>]*)(`{3,}|~{3,})\s*(\w*)')
# A code span is matched first, so that a dollar inside one is never math.
INLINE = re.compile(r'\$`(?P<tick>.+?)`\$'
                    r'|(?P<code>(?P<run>`+)(?!`).*?(?<!`)(?P=run)(?!`))'
                    r'|\$(?P<plain>[^\s$`](?:[^$`]*[^\s$`])?)\$')
BOLD = re.compile(r'\*\*(?=\S)(.+?)(?<=\S)\*\*')
HEADING = re.compile(r'#{1,6}\s+(.*?)\s*$')


def github_id(title):
    """The id GitHub gives a heading, as Doxygen spells it with MARKDOWN_ID_STYLE = GITHUB."""
    slug = re.sub(r'[^\w\- ]', '', title.lower()).replace(' ', '-')
    return 'autotoc_md' + slug if slug[:1].isdigit() else slug


def inline(line):
    kept = []  # math and code, held back so that ** inside them is not bold

    def hold(m):
        tex = m['tick'] or m['plain']
        kept.append(m[0] if tex is None else r'\f$' + tex + r'\f$')
        return f'\0{len(kept) - 1}\0'

    new = INLINE.sub(hold, line)
    if new.count('**') % 2 == 0:  # odd: bold text that runs over several lines
        new = BOLD.sub(r'<b>\1</b>', new)
    new = re.sub('\0(\\d+)\0', lambda m: kept[int(m[1])], new)
    heading = HEADING.match(line)
    if heading and any(k.startswith(r'\f$') for k in kept):
        new = new.rstrip() + ' {#' + github_id(heading[1]) + '}'
    return new


def convert(text):
    out, fence = [], None
    for line in text.split('\n'):
        m = FENCE.match(line)
        if fence is None and m:
            fence = (m[2], m[3] == 'math')
            out.append(m[1] + r'\f[' if fence[1] else line)
        elif fence is not None and m and not m[3] and m[2].startswith(fence[0]):
            out.append(m[1] + r'\f]' if fence[1] else line)
            fence = None
        else:
            out.append(line if fence is not None else inline(line))
    return '\n'.join(out)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    with open(sys.argv[1], encoding='utf-8') as f:
        sys.stdout.reconfigure(encoding='utf-8')
        sys.stdout.write(convert(f.read()))
