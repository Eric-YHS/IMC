import re
from pathlib import Path

src = Path('qem_v400.cpp').read_text()

# Token spec: 0=ws, 1=ident/keyword/number, 2=pp_line, 3=other
tok_re = re.compile(
    r'(#\s*(?:define|include|undef)[^\n]*)'  # preprocessor directives
    r'|\n+'
    r'|[ \t\r]+'
    r'|([A-Za-z_][A-Za-z0-9_]*)'
    r'|([0-9]+\.?[0-9]*(?:[eE][+-]?[0-9]+)?[fFlL]?)'
    r'|(<<=?|>>=?|->|\+\+|--|&&|\|\||==|!=|<=|>=|[+\-*/%&|^]=)'
    r'|(.)'
)

tokens = []
for m in tok_re.finditer(src):
    if m.group(1):
        tokens.append(('pp', m.group(1).strip()))
    elif m.group(0) == '\n':
        tokens.append(('nl', '\n'))
    elif m.group(0).strip() == '':
        tokens.append(('ws', ' '))
    elif m.group(2):
        tokens.append(('id', m.group(2)))
    elif m.group(3):
        tokens.append(('num', m.group(3)))
    elif m.group(4):
        tokens.append(('op', m.group(4)))
    else:
        tokens.append(('sym', m.group(5)))

# Reconstruct
out = []
prev_kind = None
prev_text = ''
for kind, text in tokens:
    if kind == 'ws':
        continue
    if kind == 'nl':
        if out and out[-1] == '\n':
            continue
        # keep newline only before preprocessor directive
        out.append('\n')
        prev_kind = 'nl'
        prev_text = '\n'
        continue
    if kind == 'pp':
        if out and out[-1] != '\n':
            out.append('\n')
        out.append(text)
        out.append('\n')
        prev_kind = 'nl'
        prev_text = '\n'
        continue
    # decide separator
    need_space = False
    if prev_kind in ('id', 'num') and kind in ('id', 'num'):
        need_space = True
    # avoid merging identifier with following underscore? handled by regex.
    if need_space:
        out.append(' ')
    out.append(text)
    prev_kind = kind
    prev_text = text

# Remove trailing newline if any
while out and out[-1] == '\n':
    out.pop()

# ensure final newline
out.append('\n')

compact = ''.join(out)
Path('qem_v400.cpp').write_text(compact)
print('minified', len(compact))
