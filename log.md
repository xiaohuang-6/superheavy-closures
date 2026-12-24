# Verification Log — PC-012453

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binaries, stage marker, and Slurm log files from the repository.
- Audited all 16,384 rows (4 box/mesh tasks × 4,096 rows; 84 complete matched ensembles of 192 nuclei spanning $Z = 108\text{--}130$, $N = 162\text{--}192$).
- Identified and quantified the proton-binding threshold sensitivity ($9{,}550 / 16{,}384$ rows with $E_{F,p} > 0$ Coulomb-confined quasibound levels; restricted to strictly bound states $E_{F,n}, E_{F,p} \le 0$, ensemble winner shifts from `(120, 184)` at 52/84 to `(114, 184)` at 33/84 vs 26/84, with 18/84 ensembles having no bound joint closure).
- Verified monotonic cross-species gap trends ($\Delta_n$ decreasing in $Z$ at $N=184$ and increasing in $Z$ at $N=172$; $\Delta_p$ decreasing in $N$ at $Z=126$ and increasing in $N$ at $Z=120$).
- Independently re-ran the radial Woods–Saxon Sturm-bisection eigensolver (and Hellmann–Feynman finite-difference `rms`) in pure Python stdlib on 8 representative nuclei (16 channels) across all 4 tasks.
- Verified 12/12 fail-closed tamper tests and byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
