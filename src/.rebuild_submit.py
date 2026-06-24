import re

s = open('submit_one.sh', 'r', encoding='utf-8').read()

# 1. Replace the minifier function definition
old_minifier = """def strip_comments(source):
    out=[]; i=0; state='normal'
    while i<len(source):
        c=source[i]; n=source[i+1] if i+1<len(source) else ''
        if state=='normal':
            if c=='/' and n=='/':
                end=source.find('\\n',i)
                if end<0: break
                out.append('\\n'); i=end
            elif c=='/' and n=='*':
                end=source.find('*/',i+2)
                if end<0: break
                out.extend('\\n' for x in source[i:end+2] if x=='\\n'); i=end+1
            else:
                out.append(c)
                if ord(c)==34: state='string'
                elif ord(c)==39: state='char'
        elif state=='string':
            out.append(c)
            if ord(c)==92 and i+1<len(source): i+=1; out.append(source[i])
            elif ord(c)==34: state='normal'
        else:
            out.append(c)
            if ord(c)==92 and i+1<len(source): i+=1; out.append(source[i])
            elif ord(c)==39: state='normal'
        i+=1
    return '\\n'.join(line.strip() for line in ''.join(out).splitlines() if line.strip())+'\\n'"""

new_minifier = """def minify(source):
    out=[]; i=0; last=' '; state='normal'; need_space=False
    n=len(source)
    while i<n:
        c=source[i]; d=source[i+1] if i+1<n else ''
        if state=='normal':
            if c=='/' and d=='/':
                end=source.find('\\n',i)
                if end<0: end=n
                nxt=source[end] if end<n else ''
                if (last.isalnum() or last=='_') and (nxt.isalnum() or nxt=='_'): need_space=True
                i=end; continue
            if c=='/' and d=='*':
                end=source.find('*/',i+2)
                if end<0: end=n
                nxt=source[end+2] if end+2<n else ''
                if (last.isalnum() or last=='_') and (nxt.isalnum() or nxt=='_'): need_space=True
                i=end+2; continue
            if c.isspace():
                j=i+1
                while j<n and source[j].isspace(): j+=1
                nxt=source[j] if j<n else ''
                if (last.isalnum() or last=='_') and (nxt.isalnum() or nxt=='_'):
                    out.append(' '); last=' '
                i=j; continue
            if need_space and (last.isalnum() or last=='_') and (c.isalnum() or c=='_'):
                out.append(' '); last=' '
            need_space=False
            if c=='#':
                if last!='\\n':
                    out.append('\\n'); last='\\n'
                state='preproc'
            out.append(c); last=c
            if ord(c)==34: state='string'
            elif ord(c)==39: state='char'
        elif state=='preproc':
            out.append(c); last=c
            if ord(c)==92 and d:
                out.append(d); last=d; i+=1
            elif c=='\\n': state='normal'
        elif state=='string':
            out.append(c); last=c
            if ord(c)==92 and d:
                out.append(d); last=d; i+=1
            elif ord(c)==34: state='normal'
        else:
            out.append(c); last=c
            if ord(c)==92 and d:
                out.append(d); last=d; i+=1
            elif ord(c)==39: state='normal'
        i+=1
    return ''.join(out)"""

if old_minifier in s:
    s = s.replace(old_minifier, new_minifier)
    print('minifier replaced')
else:
    print('minifier not found')

# 2. Replace code = strip_comments(code) with code = minify(code)
s = s.replace('code = strip_comments(code)', 'code = minify(code)')

# 3. Replace include chain and add identifier shortening
old_include = """for include in ('qem_v319.cpp', 'qem_v278.cpp'):
    token = '#include \\"' + include + '\\"'
    if token in code:
        code = code.replace(token, open(include,'r',encoding='utf-8',errors='replace').read())
code = minify(code)"""
new_include = """for include in ('qem_v391.cpp', 'qem_v370.cpp', 'qem_v320.cpp', 'qem_v319.cpp', 'qem_v278.cpp'):
    token = '#include \\"' + include + '\\"'
    if token in code:
        code = code.replace(token, open(include,'r',encoding='utf-8',errors='replace').read())

# Aggressive identifier shortening for the main file only.  The meshoptimizer
# stub is already compact; shrinking the wrapper code keeps the total payload
# under Kattis's 128 KiB source limit while preserving the original source.
macros = []
replacements = []
def add_macro(long, short):
    macros.append('#define ' + short + ' ' + long)
    replacements.append((long, short))
add_macro('vector', 'V')
add_macro('unordered_map', 'UM')
add_macro('unordered_set', 'US')
add_macro('PPMesh', 'PM')
add_macro('PPFace', 'PF')
add_macro('PPEdge', 'PE')
add_macro('PP2', 'P2')
add_macro('pp_normalize', 'pN')
add_macro('pp_cross2', 'pC')
add_macro('pp_inside_or_edge', 'pI')
add_macro('pp_read_mesh', 'pR')
add_macro('pp_write', 'pW')
add_macro('pp_edge_key', 'pE')
add_macro('int', 'I')
add_macro('float', 'G')
add_macro('size_t', 'ST')
add_macro('uint64_t', 'U64')
add_macro('uint32_t', 'U32')
add_macro('bool', 'B')
add_macro('char', 'C')
add_macro('double', 'D')
add_macro('void', 'VD')
lines = code.split('\\n')
out_lines = []
for line in lines:
    if re.match(r'#include\\s*<', line):
        out_lines.append(line)
        continue
    for long, short in replacements:
        line = re.sub(r'\\\\b' + re.escape(long) + r'\\\\b', short, line)
    out_lines.append(line)
code = '\\n'.join(macros) + '\\n' + '\\n'.join(out_lines)

code = minify(code)"""

if old_include in s:
    s = s.replace(old_include, new_include)
    print('include chain replaced')
else:
    print('include chain not found')

# 4. Remove WithUpdate declaration from mini_header
s = s.replace("size_t meshopt_simplifyWithUpdate(unsigned int*, size_t, float*, size_t, size_t, float*, size_t, const float*, size_t, const unsigned char*, size_t, float, unsigned int, float*);\\n", "")

# 5. Add WithUpdate removal from qem section
old_qem = """    qem='} // namespace meshopt\\\\nenum { meshopt_SimplifyInternalSolve=1<<29, meshopt_SimplifyInternalDebug=1<<30 };\\\\n'+simplifier[qem_start:qem_end]
    files.append({'filename':'meshoptimizer.h','code':minify(mini_header),'id':2,'session':None})
    files.append({'filename':'simplifier.cpp','code':minify(prefix+qem),'id':3,'session':None})"""
new_qem = """    qem='} // namespace meshopt\\\\nenum { meshopt_SimplifyInternalSolve=1<<29, meshopt_SimplifyInternalDebug=1<<30 };\\\\n'+simplifier[qem_start:qem_end]
    # The submission never uses meshopt_simplifyWithUpdate; dropping it saves
    # about 850 bytes of source, which is needed to stay under the limit.
    p_update = qem.find('size_t meshopt_simplifyWithUpdate')
    if p_update >= 0:
        qem = qem[:p_update]
    files.append({'filename':'meshoptimizer.h','code':minify(mini_header),'id':2,'session':None})
    files.append({'filename':'simplifier.cpp','code':minify(prefix+qem),'id':3,'session':None})"""

if old_qem in s:
    s = s.replace(old_qem, new_qem)
    print('qem section updated')
else:
    print('qem section not found')

open('submit_one.sh', 'w', encoding='utf-8', newline='\n').write(s)
print('done')
