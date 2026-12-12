# item 22: abl_oneplane - the released recipe (curve_d3t_rim's args.json) with the single-plane head.
$root = "<root>"
$py = "$root\envs\secreg\python.exe"
Set-Location "$root\work\abl12\code"
& $py tools\train_stage_a.py --backbone convnext_tiny --synth "$root\data\synth_v2" --allen "$root\data\allen_canvas_v1" `
    --backbone-weights "$root\weights\dinov3_convnext_tiny_timm.pth" --out "$root\runs\abl_oneplane" --steps 60000 --bs 24 `
    --lr 3e-4 --warmup 1000 --p-allen 0.25 --eval-every 5000 --keep-every --seed 0 --real-aug --atlas "$root\data\atlas" `
    --real-aug-p 0.7 --real-aug-frontal --real-aug-bulb --real-aug-lab 0.4 --real-aug-lab-kinds rim `
    --allen-bulb-p 0.15 --allen-front-p 0.3 --clean-allen 0.25 --abl-one-plane *> "$root\work\abl12\logs\abl_oneplane.log"
