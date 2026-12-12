# item 22: when both runs have written step 60000, average each run's steps 20k-60k (the released rule,
# fixed beforehand) and score the two averages next to the released network.
$root = "<root>"
$py = "$root\envs\secreg\python.exe"
$w = "$root\work\abl12"
while (-not ((Test-Path "$root\runs\abl_oneplane\step_60000.pt") -and (Test-Path "$root\runs\abl_nodamage\step_60000.pt"))) {
    Start-Sleep 120
    foreach ($n in "abl_oneplane", "abl_nodamage") {     # stop waiting if a run died
        $l = "$w\logs\$n.log"
        if ((Test-Path $l) -and (Select-String -Path $l -Pattern "Traceback" -Quiet)) { "$n failed" | Add-Content "$w\logs\finish.log"; exit 1 }
    }
}
Start-Sleep 60
Set-Location "$w\code"
foreach ($n in "abl_oneplane", "abl_nodamage") {
    $r = "$root\runs\$n"
    & $py tools\average_ckpts.py --ckpt "$r\step_20000.pt" "$r\step_30000.pt" "$r\step_40000.pt" "$r\step_50000.pt" "$r\step_60000.pt" `
        --out "$r\swa.pt" *>> "$w\logs\finish.log"
}
Set-Location $w
& $py abl_score.py --models "released=$root\runs\curve_d3t_rim\swa.pt" "abl_nodamage=$root\runs\abl_nodamage\swa.pt" `
    "abl_oneplane=$root\runs\abl_oneplane\swa.pt" --out "$w\item22" *> "$w\logs\abl_score.log"
"scored exit $LASTEXITCODE" | Add-Content "$w\logs\finish.log"
