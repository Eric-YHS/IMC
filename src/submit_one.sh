#!/bin/bash
# Single submission with robust error handling for Windows Git Bash
KATTIS_USER="${KATTIS_USER:-}"
KATTIS_PASS="${KATTIS_PASS:-}"
KATTIS_BASE="https://imc2.kattis.com"

if [[ -z "$KATTIS_USER" || -z "$KATTIS_PASS" ]]; then
    echo "ERROR: set KATTIS_USER and KATTIS_PASS before submitting." >&2
    exit 1
fi

PYTHON="${PYTHON:-$(which python 2>/dev/null || which python3)}"

if [[ "$1" == *.cpp ]]; then FILE="$1"
else FILE="${1}.cpp"; fi
LOCAL_RESULT="${2:-}"

if [[ ! -f "$FILE" ]]; then echo "ERROR: $FILE not found"; exit 1; fi

# Extract version from filename, e.g. qem_v254.cpp -> 254
VER=$(basename "$FILE" .cpp | sed 's/qem_v//')

echo "=== $(date): Submitting $FILE ==="
COOKIE_JAR=$(mktemp)
PAYLOAD_FILE=".submit_payload_$$.json"

# Login
LOGIN_CSRF=$(curl -s -c "$COOKIE_JAR" "$KATTIS_BASE/login" | sed -n 's/.*name="csrf_token" value="\([^"]*\)".*/\1/p')
echo "Login CSRF: ${LOGIN_CSRF:0:20}..."
curl -s -b "$COOKIE_JAR" -c "$COOKIE_JAR" -X POST "$KATTIS_BASE/login" \
    --data-urlencode "csrf_token=$LOGIN_CSRF" --data-urlencode "user=$KATTIS_USER" \
    --data-urlencode "password=$KATTIS_PASS" -o /dev/null -w "Login: %{http_code}\n"

# Build payload ONCE
python3 -c "
import json
import re
# Wrapper solvers keep proven variants as local includes.  Expand the known
# chain so Kattis always receives one self-contained translation unit, then
# minify to stay under the 128 KiB source limit.
def minify(source):
    out=[]; i=0; last=' '; state='normal'; need_space=False
    n=len(source)
    while i<n:
        c=source[i]; d=source[i+1] if i+1<n else ''
        if state=='normal':
            if c=='/' and d=='/':
                end=source.find('\n',i)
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
                if last!='\n':
                    out.append('\n'); last='\n'
                state='preproc'
            out.append(c); last=c
            if ord(c)==34: state='string'
            elif ord(c)==39: state='char'
        elif state=='preproc':
            out.append(c); last=c
            if ord(c)==92 and d:
                out.append(d); last=d; i+=1
            elif c=='\n': state='normal'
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
    return ''.join(out)
code = open('$FILE','r',encoding='utf-8',errors='replace').read()
for include in ('qem_v391.cpp', 'qem_v370.cpp', 'qem_v320.cpp', 'qem_v319.cpp', 'qem_v278.cpp'):
    token = '#include \"' + include + '\"'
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
lines = code.split('\n')
out_lines = []
for line in lines:
    if re.match(r'#include\s*<', line):
        out_lines.append(line)
        continue
    for long, short in replacements:
        line = re.sub(r'\b' + re.escape(long) + r'\b', short, line)
    out_lines.append(line)
code = '\n'.join(macros) + '\n' + '\n'.join(out_lines)
code = minify(code)
files = [{'filename':'$(basename "$FILE")','code':code,'id':1,'session':None}]
if 'meshoptimizer.h' in code:
    # The full meshoptimizer distribution is 209 KiB, above Kattis's 128 KiB
    # source limit.  This keeps only the topology-preserving QEM path and its
    # internal allocator, then removes comments before packing the submission.
    mini_header='''#pragma once
#include <assert.h>
#include <stddef.h>
#include <new>
#ifndef MESHOPTIMIZER_ALLOC_CALLCONV
#define MESHOPTIMIZER_ALLOC_CALLCONV
#endif
enum { meshopt_SimplifyLockBorder=1<<0, meshopt_SimplifySparse=1<<1, meshopt_SimplifyErrorAbsolute=1<<2, meshopt_SimplifyPrune=1<<3, meshopt_SimplifyRegularize=1<<4, meshopt_SimplifyPermissive=1<<5, meshopt_SimplifyRegularizeLight=1<<6 };
enum { meshopt_SimplifyVertex_Lock=1<<0, meshopt_SimplifyVertex_Protect=1<<1, meshopt_SimplifyVertex_Priority=1<<2 };
size_t meshopt_simplify(unsigned int*, const unsigned int*, size_t, const float*, size_t, size_t, size_t, float, unsigned int, float*);
size_t meshopt_simplifyWithAttributes(unsigned int*, const unsigned int*, size_t, const float*, size_t, size_t, const float*, size_t, const float*, size_t, const unsigned char*, size_t, float, unsigned int, float*);
class meshopt_Allocator { public: struct Storage { void* (MESHOPTIMIZER_ALLOC_CALLCONV* allocate)(size_t); void (MESHOPTIMIZER_ALLOC_CALLCONV* deallocate)(void*); }; static Storage& storage() { static Storage s={::operator new,::operator delete}; return s; } meshopt_Allocator():count(0){} ~meshopt_Allocator(){for(size_t i=count;i>0;--i)storage().deallocate(blocks[i-1]);} template<class T> T* allocate(size_t size){assert(count<24);T* r=static_cast<T*>(storage().allocate(size>size_t(-1)/sizeof(T)?size_t(-1):size*sizeof(T)));blocks[count++]=r;return r;} void deallocate(void* p){assert(count>0&&blocks[count-1]==p);storage().deallocate(p);--count;} private:void* blocks[24];size_t count;};
'''
    simplifier=open('simplifier.cpp','r',encoding='utf-8',errors='replace').read()
    prefix=simplifier[:simplifier.index('static void computeVertexIds')]
    qem_start=simplifier.index('size_t meshopt_simplifyEdge')
    qem_end=simplifier.index('size_t meshopt_simplifySloppy')
    qem='} // namespace meshopt\nenum { meshopt_SimplifyInternalSolve=1<<29, meshopt_SimplifyInternalDebug=1<<30 };\n'+simplifier[qem_start:qem_end]
    # The submission never uses meshopt_simplifyWithUpdate; dropping it saves
    # about 850 bytes of source, which is needed to stay under the limit.
    p_update = qem.find('size_t meshopt_simplifyWithUpdate')
    if p_update >= 0:
        qem = qem[:p_update]
    files.append({'filename':'meshoptimizer.h','code':mini_header,'id':2,'session':None})
    files.append({'filename':'simplifier.cpp','code':minify(prefix+qem),'id':3,'session':None})
payload = {'files':files,'language':'C++','mainclass':'','problem':'simplifygeometry'}
with open('$PAYLOAD_FILE','w',encoding='utf-8') as f: json.dump(payload, f, ensure_ascii=False)
print(f'Payload: {len(code)} bytes')
"

if [[ "${KATTIS_DRY_RUN:-}" == "1" ]]; then
    python3 -c "import json; p=json.load(open('$PAYLOAD_FILE',encoding='utf-8')); print('Dry run: files=%d payload_bytes=%d' % (len(p['files']), sum(len(f['code'].encode('utf-8')) for f in p['files'])))"
    rm -f "$PAYLOAD_FILE" "$COOKIE_JAR"
    exit 0
fi

SUBMIT_ID=""
for attempt in $(seq 1 10); do
    SUBMIT_RESULT=$(curl -s -b "$COOKIE_JAR" -X POST "$KATTIS_BASE/contests/imc2-2/problems/simplifygeometry/submit" \
        -H "Content-Type: application/json" -H "Accept: application/json" --data "@$PAYLOAD_FILE")

    SUBMIT_ID=$(echo "$SUBMIT_RESULT" | python3 -c "import sys,json; d=json.load(sys.stdin); print(d.get('submission_id',''))" 2>/dev/null)

    if [[ -n "$SUBMIT_ID" ]]; then
        echo "Submission ID: $SUBMIT_ID"
        break
    fi

    ERROR_MSG=$(echo "$SUBMIT_RESULT" | python3 -c "import sys,json; d=json.load(sys.stdin); msgs=d.get('error_messages',[]); print('; '.join(msgs))" 2>/dev/null)
    echo "Attempt $attempt: $ERROR_MSG"

    if [[ "$ERROR_MSG" == *"File-size limit"* ]]; then
        echo "Submission payload cannot be accepted without reducing source size."
        break
    fi

    # Extract wait time - use sed instead of grep -P (not available in Git Bash)
    WAIT=$(echo "$ERROR_MSG" | sed -n 's/.*regenerate in \([0-9][0-9]*\) seconds.*/\1/p')
    if [[ -n "$WAIT" ]]; then
        echo "Waiting ${WAIT}s..."
        sleep $((WAIT + 5))
    else
        echo "Waiting 60s..."
        sleep 60
    fi
done

rm -f "$PAYLOAD_FILE"

if [[ -z "$SUBMIT_ID" ]]; then
    echo "FAILED to submit $FILE"
    rm -f "$COOKIE_JAR"
    exit 1
fi

if [[ "${KATTIS_SKIP_POLL:-}" == "1" ]]; then
    echo "Submitted without polling: $SUBMIT_ID"
    rm -f "$COOKIE_JAR"
    exit 0
fi

# Poll for result
for i in $(seq 1 180); do
    sleep 5
    HTML=$(curl -s -b "$COOKIE_JAR" "$KATTIS_BASE/contests/imc2-2/submissions/$SUBMIT_ID")

    REAL_SCORE=$(echo "$HTML" | python3 -c "
import sys, re
html = sys.stdin.read()
sid = '$SUBMIT_ID'
row = re.search(r'<tr data-submission-id=\"' + re.escape(sid) + r'\".*?</tr>', html, re.S)
scope = row.group(0) if row else html
scores = re.findall(r'Accepted \(([0-9.]+)(?:/100)?\)', scope)
print(scores[0] if scores else 'N/A')
" 2>/dev/null)

    STATUS=$(python3 -c "
import sys,re
html = sys.stdin.read()
sid = '$SUBMIT_ID'
row = re.search(r'<tr data-submission-id=\"' + re.escape(sid) + r'\".*?</tr>', html, re.S)
scope = row.group(0) if row else html
if re.search(r'Accepted \([0-9.]+(?:/100)?\)', scope): print('Accepted')
else:
    for s in ['Wrong Answer', 'Runtime Error', 'Time Limit Exceeded', 'Compile Error']:
        if s in scope: print(s); break
    else: print('Running')
" <<< "$HTML" 2>/dev/null)

    echo "  [$i] $STATUS | Score: $REAL_SCORE"

    case "$STATUS" in
        Accepted*) echo ""; echo "=== RESULT: $FILE ==="; echo "Status: $STATUS"; echo "Score:  $REAL_SCORE"; echo "URL: $KATTIS_BASE/contests/imc2-2/submissions/$SUBMIT_ID"; break ;;
        "Wrong Answer"*) echo ""; echo "=== RESULT: $FILE ==="; echo "Status: $STATUS"; echo "Score:  $REAL_SCORE"; echo "URL: $KATTIS_BASE/contests/imc2-2/submissions/$SUBMIT_ID"; break ;;
        "Runtime Error"*) echo ""; echo "=== RESULT: $FILE ==="; echo "Status: $STATUS"; break ;;
        "Time Limit Exceeded"*) echo ""; echo "=== RESULT: $FILE ==="; echo "Status: $STATUS"; break ;;
        "Compile Error"*) echo ""; echo "=== RESULT: $FILE ==="; echo "Status: $STATUS"; break ;;
    esac
done

rm -f "$COOKIE_JAR"

# Record result in calibration.json if we have a submission id
if [[ -n "$SUBMIT_ID" && -n "$STATUS" && -n "$VER" ]]; then
    SCORE_ARG=""
    if [[ "$REAL_SCORE" != "N/A" && -n "$REAL_SCORE" ]]; then
        SCORE_ARG="--score $REAL_SCORE"
    fi
    LOCAL_ARG=""
    if [[ -n "$LOCAL_RESULT" && -f "$LOCAL_RESULT" ]]; then
        LOCAL_ARG="--local-file $LOCAL_RESULT"
    fi
    "$PYTHON" scripts/update_calibration.py \
        --id "$SUBMIT_ID" \
        --ver "$VER" \
        --status "$STATUS" \
        $SCORE_ARG \
        $LOCAL_ARG
fi

echo "Done: $FILE"
