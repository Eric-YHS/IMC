import re
from pathlib import Path

src = Path('qem_v400.cpp').read_text()

# Strip comments first
out = []; i = 0
while i < len(src):
    c = src[i]; n = src[i+1] if i+1 < len(src) else ''
    if c == '/' and n == '/':
        j = src.find('\n', i)
        if j < 0: break
        out.append('\n')
        i = j
    elif c == '/' and n == '*':
        j = src.find('*/', i+2)
        if j < 0: break
        out.append('\n' * src[i:j+2].count('\n'))
        i = j+1
    else:
        out.append(c)
    i += 1
src = ''.join(out)

# Token regex
word = r'[A-Za-z_][A-Za-z0-9_]*'
num = r'[0-9]+\.?[0-9]*(?:[eE][+-]?[0-9]+)?[fFlL]?'
pp = r'#\s*(?:define|include|undef|ifdef|ifndef|if|else|elif|endif)[^\n]*'
ops = r'<<=?|>>=?|\+\+|--|->|&&|\|\||==|!=|<=|>=|[+\-*/%&|^]=|\.{3}'
tok = re.compile(r'(' + pp + r')|(' + word + r')|(' + num + r')|(' + ops + r')|(.)')

tokens = []
for m in tok.finditer(src):
    if m.group(1):
        tokens.append(('pp', m.group(1).strip()))
    elif m.group(2):
        tokens.append(('id', m.group(2)))
    elif m.group(3):
        tokens.append(('num', m.group(3)))
    elif m.group(4):
        tokens.append(('op', m.group(4)))
    else:
        ch = m.group(5)
        if ch in ' \t\r\n':
            continue
        tokens.append(('sym', ch))

res = []
prev = None
for kind, text in tokens:
    if kind == 'pp':
        if res and not res[-1].endswith('\n'):
            res.append('\n')
        res.append(text)
        res.append('\n')
        prev = 'nl'
        continue
    if prev in ('id', 'num') and kind in ('id', 'num'):
        res.append(' ')
    res.append(text)
    prev = kind

if res and res[-1] != '\n':
    res.append('\n')
compact = ''.join(res)
Path('qem_v400.cpp').write_text(compact)
print('min2', len(compact))
