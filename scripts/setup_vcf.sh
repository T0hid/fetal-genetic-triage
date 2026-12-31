#!/usr/bin/env bash
# Turns on VCF analysis for the web app on a Linux server that runs it with systemd.
#
#   bash scripts/setup_vcf.sh
#
# Run it as your normal user. It asks for your sudo password when it needs it. It is safe to run again:
# finished downloads are kept and unfinished ones continue.
#
# Optional settings, given before the command:
#   FGT_DATA_DIR=/path          where to keep about 35 GB of reference data (default: next to this repository)
#   FGT_SERVICE=name            systemd service (default: fetal_triage)
#   FGT_PYTHON=/path/python     Python that runs the web app (default: read from the running service)
#   FGT_VCF_ACCESS_CODE=code    code visitors must enter before uploading (default: none)
set -euo pipefail

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
service=${FGT_SERVICE:-fetal_triage}
data=${FGT_DATA_DIR:-$(dirname "$repo")/fgt-vcf-data}
env_file=/etc/fetal_triage_vcf.env
fasta_url=https://1000genomes.s3.amazonaws.com/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz
cache_url=s3://annotation-cache/vep_cache/115_GRCh37/
clinvar_url=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz

step() { printf '\n[%s] %s\n' "$1" "$2"; }
stop() { printf '\nSTOPPED: %s\n' "$1" >&2; exit 1; }

find_python() {
  local group pid program
  group=$(systemctl show "$service" -p ControlGroup --value)
  for pid in $(cat "/sys/fs/cgroup$group/cgroup.procs" "/sys/fs/cgroup/systemd$group/cgroup.procs" 2>/dev/null); do
    program=$(tr '\0' '\n' < "/proc/$pid/cmdline" | head -n 1)
    if [[ $program == /*python* ]]; then echo "$program"; return; fi
  done
}

step 1/7 "Checking the server"
[[ $EUID -ne 0 ]] || stop "Run this as your normal user, without sudo."
[[ $(uname -sm) == "Linux x86_64" ]] || stop "This script supports 64-bit Intel or AMD Linux only."
[[ $data != *[[:space:]]* ]] || stop "The data folder path has a space: $data. Set FGT_DATA_DIR to a path without spaces."
systemctl is-active --quiet "$service" || stop "The service $service is not running. Set FGT_SERVICE to its name."
python=${FGT_PYTHON:-$(find_python)}
[[ -n $python ]] || stop "Could not find the Python that runs $service. Look at ExecStart in: systemctl cat $service. Then set FGT_PYTHON."
"$python" -c "import fastapi" || stop "$python does not have the web app installed. Set FGT_PYTHON."
service_user=$(systemctl show "$service" -p User --value)
service_user=${service_user:-root}
mkdir -p "$data/fasta" "$data/vep_cache"
data=$(cd "$data" && pwd)
free_gb=$(df --output=avail -BG "$data" | tail -n 1 | tr -dc 0-9)
[[ -f $data/.downloaded || $free_gb -ge 40 ]] || stop "$data has $free_gb GB free. 40 GB is needed. Set FGT_DATA_DIR to a larger disk."
echo "Service: $service (user $service_user)"
echo "Python:  $python"
echo "Data:    $data"

step 2/7 "Installing the VCF reader"
packages=$("$python" -c "import fastapi, pathlib; print(pathlib.Path(fastapi.__file__).parents[1])")
if [[ -w $packages ]]; then
  "$python" -m pip install --quiet "pysam>=0.22" "reportlab>=4.0"
else
  sudo -H "$python" -m pip install --quiet "pysam>=0.22" "reportlab>=4.0"
fi

step 3/7 "Installing Ensembl VEP 115.2 (can take several minutes with no output)"
mamba="$data/micromamba"
if [[ ! -x $mamba ]]; then
  curl -fL --retry 5 -o "$mamba.part" https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64
  chmod 755 "$mamba.part"
  mv "$mamba.part" "$mamba"
fi
export MAMBA_ROOT_PREFIX="$data/mamba"
make_env() {
  local prefix="$MAMBA_ROOT_PREFIX/envs/$1" program=$2
  shift 2
  # A full path and --no-rc, because a .condarc file can send named environments to another folder.
  [[ -x $prefix/bin/$program ]] || "$mamba" create -y -q --no-rc -p "$prefix" -c conda-forge -c bioconda "$@"
  [[ -x $prefix/bin/$program ]] || stop "$program was not installed in $prefix. Delete that folder and run this again."
}
make_env vep vep ensembl-vep=115.2
make_env aws aws awscli

step 4/7 "Downloading the reference genome (about 0.9 GB, GRCh37)"
fasta="$data/fasta/hs37d5.fa"
if [[ ! -f $fasta.fai ]]; then
  [[ -f $fasta.gz ]] || { curl -fL --retry 5 -C - -o "$fasta.gz.part" "$fasta_url"; mv "$fasta.gz.part" "$fasta.gz"; }
  # The published file has padding after the gzip data, which gzip reports as a warning (exit code 2).
  gzip -dc "$fasta.gz" > "$fasta" || [[ $? -eq 2 ]] || stop "The reference genome could not be unpacked. Delete $fasta.gz and run this again."
  "$python" -c "import pysam, sys; pysam.faidx(sys.argv[1])" "$fasta"
  rm "$fasta.gz"
fi

step 5/7 "Downloading the VEP annotation data (about 25 GB, this is the long step)"
"$MAMBA_ROOT_PREFIX/envs/aws/bin/aws" s3 sync --no-sign-request --region eu-west-1 --only-show-errors "$cache_url" "$data/vep_cache/"
touch "$data/.downloaded"

step 6/7 "Downloading ClinVar, so that known disease-causing variants are recognised (about 0.2 GB)"
# Kept once it is there. To take a newer release, delete this folder and run the script again.
clinvar="$data/clinvar/clinvar.vcf.gz"
mkdir -p "$data/clinvar"
if [[ ! -f $clinvar.tbi ]]; then
  curl -fL --retry 5 -o "$clinvar.part" "$clinvar_url"
  curl -fL --retry 5 -o "$clinvar.md5" "$clinvar_url.md5"
  [[ $(md5sum < "$clinvar.part" | cut -d' ' -f1) == $(cut -d' ' -f1 "$clinvar.md5") ]] || stop "The ClinVar download is damaged. Run this again."
  mv "$clinvar.part" "$clinvar"
  "$python" -c "import pysam, sys; pysam.tabix_index(sys.argv[1], preset='vcf', force=True)" "$clinvar"
fi

step 7/7 "Turning it on"
code=${FGT_VCF_ACCESS_CODE:-$(sudo sed -n 's/^FGT_VCF_ACCESS_CODE=//p' "$env_file" 2>/dev/null || true)}
[[ $code =~ ^[A-Za-z0-9._-]*$ ]] || stop "The access code may use letters, numbers, dot, dash and underscore only."
vep_bin="$MAMBA_ROOT_PREFIX/envs/vep/bin"
vep="env PATH=$vep_bin:/usr/bin:/bin $vep_bin/vep"
settings=(
  FGT_VCF_UPLOAD=1
  "FGT_VCF_ACCESS_CODE=$code"
  FGT_GENOME_BUILD=GRCh37
  "FGT_REFERENCE_FASTA=$fasta"
  "FGT_VEP_CACHE=$data/vep_cache"
  FGT_VEP_CACHE_VERSION=115
  FGT_VEP_FORKS=4
  "FGT_CLINVAR_VCF=$clinvar"
  "FGT_VEP_COMMAND=\"$vep\""
)
sudo install -m 600 /dev/null "$env_file"
printf '%s\n' "${settings[@]}" | sudo tee "$env_file" > /dev/null
sudo mkdir -p "/etc/systemd/system/$service.service.d"
printf '[Service]\nEnvironmentFile=%s\n' "$env_file" | sudo tee "/etc/systemd/system/$service.service.d/vcf.conf" > /dev/null

# The same check as the web page, run as the service user, plus VEP and ClinVar on one well-known allele.
checks=("${settings[@]:2:6}" "FGT_VEP_COMMAND=$vep")
sudo -u "$service_user" -H env "PYTHONPATH=$repo/src" "${checks[@]}" "$python" - <<'PY' || stop "The service user cannot use the reference data. The website was not restarted."
from fgt.case.annotate import AnnotationResources, Annotator
from fgt.case.variants import Reference

resources = AnnotationResources.from_env()
annotator = Annotator(resources, Reference(resources.fasta, resources.genome_build))
allele = "4-1806119-G-A"
note = annotator.annotate([allele], use_clinvar=True)[allele]
genes = {t.symbol for t in note.transcripts}
assert "FGFR3" in genes, f"VEP gave {genes} for an FGFR3 allele"
assert note.clinvar and "athogenic" in note.clinvar.significance, "ClinVar did not list the achondroplasia allele"
found = annotator.provenance()
print(f"VEP {found['vep_version']} with cache {found['vep_cache']} and ClinVar {found['clinvar_release']} work")
PY

sudo systemctl daemon-reload
sudo systemctl restart "$service"
sleep 5
systemctl is-active --quiet "$service" || stop "The service did not start. See: journalctl -u $service -n 50"
printf '\nDONE. Open the website and choose "VCF analysis".\n'
[[ -n $code ]] || echo "Anyone who can open the website can upload. To require a code: FGT_VCF_ACCESS_CODE=your-code bash scripts/setup_vcf.sh"
