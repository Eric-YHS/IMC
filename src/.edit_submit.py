import re
s = open('submit_one.sh', 'r', encoding='utf-8').read()

insert_marker = "code = minify(code)"
idx = s.find(insert_marker)
if idx < 0:
    print('marker not found')
    exit(1)

insert_text = """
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

"""

s = s[:idx] + insert_text + s[idx:]

# Remove WithUpdate declaration from mini_header
s = s.replace("size_t meshopt_simplifyWithUpdate(unsigned int*, size_t, float*, size_t, size_t, float*, size_t, const float*, size_t, const unsigned char*, size_t, float, unsigned int, float*);\n", "")

# Add WithUpdate removal from qem section before files.append for simplifier.cpp
old_qem_block = """    qem='} // namespace meshopt\\\\nenum { meshopt_SimplifyInternalSolve=1<<29, meshopt_SimplifyInternalDebug=1<<30 };\\\\n'+simplifier[qem_start:qem_end]
    files.append({'filename':'meshoptimizer.h','code':minify(mini_header),'id':2,'session':None})
    files.append({'filename':'simplifier.cpp','code':minify(prefix+qem),'id':3,'session':None})"""
new_qem_block = """    qem='} // namespace meshopt\\\\nenum { meshopt_SimplifyInternalSolve=1<<29, meshopt_SimplifyInternalDebug=1<<30 };\\\\n'+simplifier[qem_start:qem_end]
    # The submission never uses meshopt_simplifyWithUpdate; dropping it saves
    # about 850 bytes of source, which is needed to stay under the limit.
    p_update = qem.find('size_t meshopt_simplifyWithUpdate')
    if p_update >= 0:
        qem = qem[:p_update]
    files.append({'filename':'meshoptimizer.h','code':minify(mini_header),'id':2,'session':None})
    files.append({'filename':'simplifier.cpp','code':minify(prefix+qem),'id':3,'session':None})"""
if old_qem_block in s:
    s = s.replace(old_qem_block, new_qem_block)
    print('qem block updated')
else:
    print('qem block not found')

open('submit_one.sh', 'w', encoding='utf-8', newline='\n').write(s)
print('done')
