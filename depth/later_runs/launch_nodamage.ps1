# item 22: abl_nodamage - intact synthetic sections (same preset, seeds and counts as synth_v2, damage
# off), then the released recipe (curve_d3t_rim's args.json) with the damage of --real-aug off.
# Validation during training is on synth_v2's own (damaged) validation shards, so the curves compare with the release.
$root = "<root>"
$py = "$root\envs\secreg\python.exe"
$log = "$root\work\abl12\logs"
Set-Location "$root\work\abl12\code"
& $py tools\make_synth_cache.py --atlas "$root\data\atlas" --out "$root\data\synth_v2_nodamage" --split train --start 0 `
    --count 42000 --preset v2 --no-damage *> "$log\synth_nodamage_train.log"
if ($LASTEXITCODE -ne 0) { exit 1 }
& $py tools\make_synth_cache.py --atlas "$root\data\atlas" --out "$root\data\synth_v2_nodamage" --split val --start 0 `
    --count 1000 --preset v2 --no-damage *> "$log\synth_nodamage_val.log"
if ($LASTEXITCODE -ne 0) { exit 1 }
& $py tools\train_stage_a.py --backbone convnext_tiny --synth "$root\data\synth_v2_nodamage" --synth-val "$root\data\synth_v2" `
    --allen "$root\data\allen_canvas_v1" `
    --backbone-weights "$root\weights\dinov3_convnext_tiny_timm.pth" --out "$root\runs\abl_nodamage" --steps 60000 --bs 24 `
    --lr 3e-4 --warmup 1000 --p-allen 0.25 --eval-every 5000 --keep-every --seed 0 --real-aug --atlas "$root\data\atlas" `
    --real-aug-p 0.7 --real-aug-frontal --real-aug-bulb --real-aug-lab 0.4 --real-aug-lab-kinds rim `
    --allen-bulb-p 0.15 --allen-front-p 0.3 --clean-allen 0.25 --abl-no-damage *> "$log\abl_nodamage.log"
