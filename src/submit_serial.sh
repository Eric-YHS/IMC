#!/bin/bash
# Serial submission: submit ONE version, wait for result, then next.
# Usage: bash submit_serial.sh qem_v139 qem_v138 qem_v136 ...

KATTIS_USER="${KATTIS_USER:-}"
KATTIS_PASS="${KATTIS_PASS:-}"
KATTIS_BASE="https://imc2.kattis.com"

if [[ -z "$KATTIS_USER" || -z "$KATTIS_PASS" ]]; then
    echo "ERROR: set KATTIS_USER and KATTIS_PASS before submitting." >&2
    exit 1
fi

for FILE_BASE in "$@"; do
    if [[ "$FILE_BASE" == *.cpp ]]; then
        FILE="$FILE_BASE"
    else
        FILE="${FILE_BASE}.cpp"
    fi

    if [[ ! -f "$FILE" ]]; then
        echo "SKIP: $FILE not found"
        continue
    fi

    echo "=== $(date): Submitting $FILE ==="

    COOKIE_JAR=$(mktemp)

    # Login
    LOGIN_CSRF=$(curl -s -c "$COOKIE_JAR" "$KATTIS_BASE/login" | \
        sed -n 's/.*name="csrf_token" value="\([^"]*\)".*/\1/p')
    curl -s -b "$COOKIE_JAR" -c "$COOKIE_JAR" \
        -X POST "$KATTIS_BASE/login" \
        --data-urlencode "csrf_token=$LOGIN_CSRF" \
        --data-urlencode "user=$KATTIS_USER" \
        --data-urlencode "password=$KATTIS_PASS" \
        -o /dev/null -w "Login: %{http_code}\n"

    # Submit
    PAYLOAD_FILE=".submit_payload.json"
    python3 -c "
import json
code = open('$FILE','r',encoding='utf-8',errors='replace').read()
payload = {'files':[{'filename':'$(basename "$FILE")','code':code,'id':1,'session':None}],'language':'C++','mainclass':'','problem':'simplifygeometry'}
with open('$PAYLOAD_FILE','w',encoding='utf-8') as f:
    json.dump(payload, f, ensure_ascii=False)
print(f'Payload: {len(code)} bytes')
"

    for attempt in $(seq 1 10); do
        SUBMIT_RESULT=$(curl -s -b "$COOKIE_JAR" \
            -X POST "$KATTIS_BASE/contests/imc2-2/problems/simplifygeometry/submit" \
            -H "Content-Type: application/json" \
            -H "Accept: application/json" \
            --data "@$PAYLOAD_FILE")
        rm -f "$PAYLOAD_FILE"

        SUBMIT_ID=$(echo "$SUBMIT_RESULT" | python3 -c "import sys,json; d=json.load(sys.stdin); print(d.get('submission_id',''))" 2>/dev/null)
        if [[ -n "$SUBMIT_ID" ]]; then
            echo "Submission ID: $SUBMIT_ID"
            break
        fi

        ERROR_MSG=$(echo "$SUBMIT_RESULT" | python3 -c "import sys,json; d=json.load(sys.stdin); msgs=d.get('error_messages',[]); print('; '.join(msgs))" 2>/dev/null)
        echo "Attempt $attempt: $ERROR_MSG"

        # Extract wait time from error message
        WAIT=$(echo "$ERROR_MSG" | grep -oP '\d+(?= seconds)')
        if [[ -n "$WAIT" ]]; then
            echo "Waiting ${WAIT}s..."
            sleep $((WAIT + 5))
        else
            sleep 60
        fi
    done

    if [[ -z "$SUBMIT_ID" ]]; then
        echo "FAILED to submit $FILE"
        rm -f "$COOKIE_JAR"
        continue
    fi

    # Poll for result
    for i in $(seq 1 120); do
        sleep 5
        HTML=$(curl -s -b "$COOKIE_JAR" "$KATTIS_BASE/contests/imc2-2/submissions/$SUBMIT_ID")

        REAL_SCORE=$(echo "$HTML" | python3 -c "
import sys, re
html = sys.stdin.read()
m = re.search(r'data-type=\"status\".*?<span>([^<]+(?:\(([^)]+)\))?)</span>', html)
if m:
    sm = re.search(r'\(([^)]+)\)', m.group(0))
    if sm: print(sm.group(1))
    else: print('N/A')
else:
    m2 = re.search(r'judgement-group-score[^>]*>\(([^/]+)/100\)<', html)
    if m2: print(m2.group(1))
    else: print('N/A')
" 2>/dev/null)

        STATUS=$(echo "$HTML" | python3 -c "
import sys, re
html = sys.stdin.read()
m = re.search(r'is-status-([^\"]+)\".*?<span>([^<]+)</span>', html)
if m: print(m.group(2).strip())
else:
    for s in ['Accepted', 'Wrong Answer', 'Runtime Error', 'Time Limit Exceeded', 'Compile Error']:
        if s in html: print(s); break
    else: print('Running' if ('Running' in html or 'judging' in html.lower()) else 'Pending')
" 2>/dev/null)

        echo "  [$i] $STATUS | Score: $REAL_SCORE"

        case "$STATUS" in
            Accepted|"Wrong Answer"|"Runtime Error"|"Time Limit Exceeded"|"Compile Error")
                echo ""
                echo "=== RESULT: $FILE ==="
                echo "Status: $STATUS"
                echo "Score:  $REAL_SCORE"
                echo "URL: $KATTIS_BASE/contests/imc2-2/submissions/$SUBMIT_ID"
                break
                ;;
        esac
    done

    rm -f "$COOKIE_JAR"
    echo ""
done

echo "=== All submissions complete ==="
