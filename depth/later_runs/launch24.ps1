# item 24: item 18's grouping run (item17_stray_joins.py + item17_verdicts.py) on FathomScan <commit>.
param([string]$Commit)
$Root = "<root>\paper"
$W = "<root>\work\req13"
$V = "$Root\v050_$Commit"
$env:DEPTH_MODELS = "$Root\models"
$env:BRAINGLOBE_DIR = "$Root\brainglobe"
$env:PYTHONUNBUFFERED = "1"
$env:PYTHONPATH = "$V\DEPTH;$V\FathomScan"
$Out = "$W\out_$Commit"
& "$Root\env\python.exe" "$W\run24.py" joins "$W\item11" "DEPTH-paper-data\11_slide_model\fathomscan_sections.json" $Out real_held_out allen_test_v3 real_tuning *> "$W\run_$Commit.log"
"joins exit $LASTEXITCODE" | Add-Content "$W\progress_$Commit.log"
& "$Root\env\python.exe" "$W\run24.py" verdicts "$W\item11" $Out *> "$W\verdicts_$Commit.log"
"verdicts exit $LASTEXITCODE" | Add-Content "$W\progress_$Commit.log"
