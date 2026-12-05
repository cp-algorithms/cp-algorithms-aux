"""Stage and request one eight-minute, single-core Milan allocation."""
import json
import re
import subprocess
import sys
from measure import here,work,hash_file

assert sys.argv[1:] in ([],["--cubic"],["--cubic-resolved"],["--packed"],["--three"],["--three-blocks"],["--signs"],["--low-words"],["--low-fixed"],["--half-weights"])
cubic=bool(sys.argv[1:])
prefix={"--cubic":"cubic-milan","--cubic-resolved":"cubic-milan-resolved","--packed":"packed-cubic-milan","--three":"three-cubic-milan"}.get(sys.argv[-1],"milan")
if sys.argv[1:]==["--three-blocks"]:prefix="blocked-cubic-milan"
if sys.argv[1:]==["--signs"]:prefix="signs-cubic-milan"
if sys.argv[1:]==["--low-words"]:prefix="low-words-milan"
if sys.argv[1:]==["--low-fixed"]:prefix="low-fixed-milan"
if sys.argv[1:]==["--half-weights"]:prefix="half-weights-milan"
task="lc-fft-cubic" if cubic else "lc-fft-reg-pair"
plan=json.loads((here/(prefix+"-staging.json")).read_bytes())
assert re.fullmatch(task+r"-20261204-[0-9a-f]{12}",plan["directory"])
assert re.fullmatch(r"[0-9a-f]{64}",plan["manifest"])
archive=work/prefix/"packet.tar.gz"
assert hash_file(archive)==plan["packet"]
receipt=here/(prefix+"-job.json")
if receipt.exists():
    print(receipt.read_text())
else:
    remote="/cluster/scratch/okulkov/"+plan["directory"]
    link=""
    if cubic:
        old=plan["reuse"]
        assert re.fullmatch(r"/cluster/scratch/okulkov/lc-fft-reg-pair-20261204-[0-9a-f]{12}",old)
        link=f"ln -s -- {old}/in {old}/lib {old}/seed.so ."
    command=f"""set -eu
umask 077
test -d /cluster/scratch/okulkov
if test -s {remote}/receipt; then cat {remote}/receipt; exit; fi
mkdir {remote}
cd {remote}
tar -xzf -
{link}
test "$(sha256sum files.sha256 | cut -c1-64)" = {plan["manifest"]}
sha256sum --check --quiet files.sha256
test -z "$(squeue --me --name={task} --noheader)"
sbatch --parsable milan.sbatch > receipt
cat receipt"""
    with archive.open("rb") as f:
        result=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=8","-o","ConnectionAttempts=1","euler",command],
                              stdin=f,capture_output=True,timeout=200)
    if result.returncode: raise SystemExit(result.stderr.decode()+result.stdout.decode())
    job=result.stdout.decode().strip().split(";")[0]
    assert job.isdecimal(),result.stdout
    with receipt.open("x") as f:json.dump(dict(job=job,directory=remote,manifest=plan["manifest"]),f,indent=2)
    print(job,remote,flush=True)
