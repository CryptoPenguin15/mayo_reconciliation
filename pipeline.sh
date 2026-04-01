#!/usr/bin/env bash
set -e

SECONDS=0
# argument parsing
NAME=""
N=""
O=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        -name)
            NAME="$2"
            shift 2
            ;;
        -n)
            N="$2"
            shift 2
            ;;
        -o)
            O="$2"
            shift 2
            ;;
        *)
            echo "Unknown argument: $1"
            exit 1
            ;;
    esac
done

# validation
if [[ -z "$NAME" || -z "$N" || -z "$O" ]]; then
    echo "Usage: $0 -name <instance> -n <n> -o <oil>"
    exit 1
fi

# compute v = n - o
V=$((N - O))

echo "[+] Instance: $NAME"
echo "[+] n=$N, o=$O, v=$V"

# pipeline
# convert PK to MQ
PYTHONUNBUFFERED=1 sage convert_pk_mq.sage -o "${NAME}.mq" "${NAME}.txt"

# build solver
cd m4gb
make "bin/solver_m4gb_n${V}_gf16"
cd ..

# run reconciliation
PYTHONUNBUFFERED=1 sage reconciliation_m4gb.sage \
  --input "${NAME}.mq" \
  --oil-count "$O" \
  --m4gb-bin "./m4gb/bin/solver_m4gb_n${V}_gf16" \
  --workdir recon_work

echo "Elapsed: $SECONDS seconds"
