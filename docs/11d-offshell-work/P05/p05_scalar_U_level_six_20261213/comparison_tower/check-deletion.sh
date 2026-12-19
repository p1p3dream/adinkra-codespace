#!/bin/sh
# Read-only receipt verification. Does not launch any calculation.
set -eu
cd "$(dirname "$0")"
for s in deletion transfer661 return661 loops651 axis627 vector615 pfaffian606 one-scalar five-slot spin-jet517 descent509 band497 band440 pair-gate cycle330 return330 spin12-gate ten-gate ten-casimir ten-rank ten-space
do
    shasum -a 256 -c "$s.sha256"
done
