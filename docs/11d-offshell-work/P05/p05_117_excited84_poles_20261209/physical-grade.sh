#!/bin/sh
set -eu
D=$1; T=$2; V=$3; j=$4; rows=$5
case $j in
1) h=90b89944de4ffa955ad15fafae808b1f0ae6fc201fc1e23ea7e2636dbaafeaa4;;
3) h=5b783b37af7eba2bb4a7fcef6b566239d3c2801711a8799539651272a75b7794;;
5) h=575e3097d5210d35ed83199d7823e731e2156a845bfbe8a83bab213d02b59689;;
7) h=b93bd365f657dbddf14fc5eadfd182a46c903a4e903e51bbb9d083250f3cb8b0;;
*) exit 2;;esac
[ "$(shasum -a 256 "$rows" | cut -d' ' -f1)" = 3f66aa40c3a715b84ecd12673b41b97ecf0dc739c3636d14ec22833c92162d73 ]
mkdir "$D/j$j"
"$D/build/release/poles" "$T/tables.json" "$T/D_eta-single117-equation.json.gz" "$rows" "$V/j$j/transport.tsv" "$h" > "$D/j$j/matrix.partial" 2>"$D/j$j/log"
mv "$D/j$j/matrix.partial" "$D/j$j/matrix.json"
