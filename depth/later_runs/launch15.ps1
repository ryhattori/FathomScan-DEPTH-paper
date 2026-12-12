# the DeepSlice test set through the full pipeline (gt_full.py --variant full), FathomScan e0f56e4 + DEPTH 0.5.0, once.
$Root = "<root>\paper"
$V = "$Root\v050_e0f56e4"
$L = "<root>\work\req15\gt_full.log"
$env:DEPTH_MODELS = "$Root\models"; $env:BRAINGLOBE_DIR = "$Root\brainglobe"; $env:PYTHONUNBUFFERED = "1"
$env:DEPTH_TAG = "0_5_0"; $env:PYTHONPATH = "$V\DEPTH;$V\FathomScan"
Remove-Item Env:FATHOMSCAN_SNAP_DEPTH_MASK -ErrorAction SilentlyContinue
$O = "$Root\out\req15_main"
Set-Location "$Root\code"
"start $(Get-Date)" | Out-File $L
& "$Root\env\python.exe" -c "import fathomscan.atlas as A, depth_registration; print(A.__file__, hasattr(A, '_atlas_ml_wide'), depth_registration.__file__)" *>> $L
& "$Root\env\python.exe" analysis\gt_full.py --gt <root>\data\deepslice_gt --depth $Root\out\gt050\depth_rules.json --work "$Root\work\r15_gt" --out $O --variant full *>> $L
"gt_full exit $LASTEXITCODE $(Get-Date)" | Out-File -Append $L
Remove-Item -Recurse -Force "$Root\work\r15_gt" -ErrorAction SilentlyContinue
"R15 DONE" | Out-File -Append $L
