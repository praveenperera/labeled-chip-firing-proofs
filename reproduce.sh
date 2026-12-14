#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

echo "==> Checking data SHA-256 checksums"
(cd data && sha256sum -c SHA256SUMS.txt)

echo "==> 1/4: First-principles star verification (m=2 k=2..4; m=3 k=2,3 across Protocols A, B, C; Fig. 5 erratum)"
go run verify/verify_star.go

echo "==> 2/4: Unfolded star k=3,4 verification and exact reverse-recurrence test (n=7,9)"
go run verify/verify_extra.go

echo "==> 3/4: Odd-line unique mode identity (n=3,5,7 across all 3 HMP protocols; m=2..10 central sweep)"
go run verify/verify_line_mode.go

echo "==> 4/4: Integrity audit of 15-chip (6,941) and 17-chip (17,009) tables and 11-chip Bruhat obstruction"
go run verify/verify_data.go

echo "==> All independent CPU checks passed."
