# Six exact rank controls at the first momentum

Date: 2026-10-30. Six charge pairs, one from each of the six distinct nonzero-count strata in the `p=e0` support screen, were exported by an independent dense GPU product. The selected pair indices were `0, 1, 2, 16, 17, 18`. `p04-representatives-p0.bin` contains their six 352-by-352 signed 32-bit matrices, SHA-256 `d3133d893acba903fcd94edf219ad713278c31117a10ca5fd69e75916e9f96a4`.

Each 320-by-320 gauge-quotient block splits into support components no larger than 10 by 10. Exact rational elimination on those small components gives ranks **145, 70, 122, 262, 262, 258**, respectively. The complete component-rank histograms and input-support cross-checks are in `representative-ranks.json`. The small exact control is reproducible with `scripts/offshell11/verify_p04_representative_ranks.py`; the dense GPU producer is `cuda/p04_export_p0_representative_defects.cu`, SHA-256 `409f2aa360ebbedc5b74bdf8095e12ab25639ccc888e198d1e8172e2bef0c3e1`.

These six samples do **not** prove that all pairs in the same support-count stratum have the same rank. The exact 145-rank pair-zero nullspace certificate is separately recorded in `../first-slice-20261030/`.
