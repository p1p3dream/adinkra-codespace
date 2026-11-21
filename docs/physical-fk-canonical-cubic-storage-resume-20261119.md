# Canonical cubic job resumed after storage exhaustion

19 November 2026. The root filesystem reached zero available bytes. The old canonical worker reached group 24, word 274 and batch 12,667 durably. Its next-generation temporary lane file is empty and never referenced by the committed checkpoint. The independent terminal audit matches the committed event hash and all nine generation-274 lane files. Published columns and the old directory were left intact.

The output was copied byte for byte to an SSD-backed working directory at `/mnt/data/fk-resume-20261119.d84iRB/probe-output`. The copied terminal receipt matches the original, and an independent checksum pass reports no differences. The unchanged executable reauthenticated group 24 and resumed at word 274. The successful launch selects groups 24 through 43, rather than trying to run from the already published group 1. New durable commits are present on the new disk.

The interrupted Maxwell route compiler's scratch files were moved to the same SSD-backed work root. Its first complete 176-input field and downstream ranks were recovered without changing the numerical operands. The root filesystem still has little headroom, but ongoing writes for these jobs use the SSD work directory.

[Checkpoint verification and migration receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/canonical-cubic-storage-recovery-group24-20261119/).
