#!/usr/bin/env bash
# Portable extraction of the group-level FSL mask calculations used for the
# reported COMPASS analyses. No study data or generated masks are bundled.

set -euo pipefail
export FSLOUTPUTTYPE=NIFTI_GZ

usage() {
  cat <<'EOF'
Usage:
  prepare_COMPASS_tissue_masks.sh \
    --group-mean-epi FILE \
    --functional-mask FILE \
    --anatomical-mask FILE \
    --gm-prob FILE --wm-prob FILE --csf-prob FILE \
    --output-dir DIRECTORY [--overwrite] [--keep-work]

Inputs are the dataset-level normalized group mean EPI, the original GIFT
functional mask, and anatomical/tissue priors. FSL must be available.
EOF
}

group_mean_epi=""
functional_mask=""
anatomical_mask=""
gm_prob=""
wm_prob=""
csf_prob=""
output_dir=""
overwrite=0
keep_work=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --group-mean-epi) group_mean_epi="$2"; shift 2 ;;
    --functional-mask) functional_mask="$2"; shift 2 ;;
    --anatomical-mask) anatomical_mask="$2"; shift 2 ;;
    --gm-prob) gm_prob="$2"; shift 2 ;;
    --wm-prob) wm_prob="$2"; shift 2 ;;
    --csf-prob) csf_prob="$2"; shift 2 ;;
    --output-dir) output_dir="$2"; shift 2 ;;
    --overwrite) overwrite=1; shift ;;
    --keep-work) keep_work=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

for command_name in fslmaths fslstats flirt; do
  command -v "$command_name" >/dev/null 2>&1 || {
    echo "Required FSL command not found: $command_name" >&2
    exit 3
  }
done

declare -A required_inputs=(
  [group_mean_epi]="$group_mean_epi"
  [functional_mask]="$functional_mask"
  [anatomical_mask]="$anatomical_mask"
  [gm_prob]="$gm_prob"
  [wm_prob]="$wm_prob"
  [csf_prob]="$csf_prob"
)
for input_name in "${!required_inputs[@]}"; do
  input_path="${required_inputs[$input_name]}"
  if [[ -z "$input_path" || ! -f "$input_path" ]]; then
    echo "Missing $input_name input: $input_path" >&2
    exit 4
  fi
done
if [[ -z "$output_dir" ]]; then
  echo "--output-dir is required." >&2
  exit 4
fi

mkdir -p "$output_dir"
output_dir="$(cd "$output_dir" && pwd -P)"
if [[ "$output_dir" == "/" || "$output_dir" == "$HOME" ]]; then
  echo "Refusing unsafe output directory: $output_dir" >&2
  exit 5
fi

work_dir="$(mktemp -d "$output_dir/.compass-mask-work.XXXXXX")"
cleanup() {
  if [[ $keep_work -eq 0 && -d "$work_dir" ]]; then
    rm -rf -- "$work_dir"
  fi
}
trap cleanup EXIT

region_dir="$work_dir/region_masks"
mkdir -p "$region_dir"

# Preserve the exact production support: the original GIFT mask is
# binarized but never enlarged or rebuilt from anatomy or EPI intensity.
fslmaths "$functional_mask" -bin "$work_dir/funcmask.nii.gz"
funcmask="$work_dir/funcmask.nii.gz"
fslmaths "$group_mean_epi" -mul "$funcmask" "$work_dir/funcfile.nii.gz"
funcfile="$work_dir/funcfile.nii.gz"

# The production script used five successive erosions despite an older
# comment saying four. Five is intentionally retained here.
fslmaths "$anatomical_mask" -ero -ero -ero -ero -ero \
  "$work_dir/anatmask_eroded.nii.gz"

flirt -ref "$funcmask" -in "$anatomical_mask" \
  -out "$region_dir/anatmask_resam.nii.gz" -usesqform -applyxfm
fslmaths "$region_dir/anatmask_resam.nii.gz" -bin \
  "$region_dir/anatmask_resam.nii.gz"
flirt -ref "$funcmask" -in "$work_dir/anatmask_eroded.nii.gz" \
  -out "$region_dir/anatmask_eroded_resam.nii.gz" -usesqform -applyxfm
fslmaths "$region_dir/anatmask_eroded_resam.nii.gz" -bin \
  "$region_dir/anatmask_eroded_resam.nii.gz"

# These two intermediates were generated in the production COMPASS script.
# They do not alter the preserved GIFT mask but are retained in the traced
# computation so the release path matches what was actually run.
fslmaths "$funcmask" -max "$region_dir/anatmask_resam.nii.gz" \
  "$work_dir/max_anatmask_tmp_funcmask.nii.gz"
fslmaths "$region_dir/anatmask_resam.nii.gz" -s 6 -thr 0.1 -bin \
  "$work_dir/anatmask_resam_tmp_smoothed.nii.gz"
fslmaths "$group_mean_epi" -Tmean -thrP 5 -bin \
  "$work_dir/funcfile_unmasked_tmp_thrP5.nii.gz"

flirt -ref "$funcmask" -in "$gm_prob" \
  -out "$region_dir/GMprob_tmp_resam.nii.gz" -usesqform -applyxfm
flirt -ref "$funcmask" -in "$wm_prob" \
  -out "$region_dir/WMprob_tmp_resam.nii.gz" -usesqform -applyxfm
flirt -ref "$funcmask" -in "$csf_prob" \
  -out "$region_dir/CSFprob_tmp_resam.nii.gz" -usesqform -applyxfm

# Susceptibility and edge definitions.
fslmaths "$funcfile" -Tmean -thr 0 \
  -mul "$region_dir/anatmask_resam.nii.gz" -mul "$funcmask" \
  "$region_dir/funcfile_tmp_tmean_thresholded.nii.gz"
read -r _ intensity_max <<< "$(fslstats \
  "$region_dir/funcfile_tmp_tmean_thresholded.nii.gz" -l 0.01 -r)"
fslmaths "$region_dir/funcfile_tmp_tmean_thresholded.nii.gz" \
  -div "$intensity_max" "$region_dir/Suscept_almost_tmp_prob.nii.gz"
fslmaths "$region_dir/Suscept_almost_tmp_prob.nii.gz" \
  -mul -1 -add 0.25 -thr 0 -mul 4 -mul "$funcmask" \
  -mul "$region_dir/anatmask_resam.nii.gz" \
  "$region_dir/Susceptibility_tmp_prob.nii.gz"
read -r _ susceptibility_max <<< "$(fslstats \
  "$region_dir/Susceptibility_tmp_prob.nii.gz" -R)"
fslmaths "$region_dir/Susceptibility_tmp_prob.nii.gz" \
  -div "$susceptibility_max" "$region_dir/Susceptibility_prob.nii.gz"
fslmaths "$region_dir/Susceptibility_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/Susceptibility_mask.nii.gz"

fslmaths "$funcmask" -ero -fmean \
  "$region_dir/eroded_smoothed_tmp_func.nii.gz"
fslmaths "$region_dir/anatmask_resam.nii.gz" -ero -fmean \
  "$region_dir/eroded_smoothed_tmp_anat.nii.gz"
fslmaths "$funcmask" -sub "$region_dir/Susceptibility_mask.nii.gz" \
  -sub "$region_dir/eroded_smoothed_tmp_func.nii.gz" -thr 0 \
  "$region_dir/Edge_prob.nii.gz"
fslmaths "$region_dir/Edge_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/Edge_mask.nii.gz"

# GM, WM, and CSF maps after removing edge and susceptibility evidence.
for tissue in GM WM CSF; do
  fslmaths "$region_dir/${tissue}prob_tmp_resam.nii.gz" \
    -sub "$region_dir/Edge_prob.nii.gz" \
    -sub "$region_dir/Susceptibility_prob.nii.gz" -thr 0 \
    -mul "$funcmask" "$region_dir/${tissue}_prob.nii.gz"
  fslmaths "$region_dir/${tissue}_prob.nii.gz" -thrP 67 -bin \
    "$region_dir/${tissue}_mask.nii.gz"
done

fslmaths "$region_dir/anatmask_resam.nii.gz" \
  -sub "$region_dir/GM_prob.nii.gz" -thr 0 "$region_dir/GM_inv_prob.nii.gz"
fslmaths "$region_dir/GM_inv_prob.nii.gz" -thr 0.6 -bin \
  "$region_dir/GM_inv_mask.nii.gz"
fslmaths "$region_dir/GM_prob.nii.gz" -bin "$region_dir/GM_tmp_allmask.nii.gz"
fslmaths "$region_dir/GM_prob.nii.gz" -fmean \
  -sub "$region_dir/GM_tmp_allmask.nii.gz" -thr 0 \
  "$region_dir/GM_tmp_outerprob.nii.gz"
fslmaths "$region_dir/GM_tmp_outerprob.nii.gz" \
  -add "$region_dir/GM_prob.nii.gz" "$region_dir/GM_extended_prob.nii.gz"

fslmaths "$region_dir/anatmask_eroded_resam.nii.gz" \
  -mul "$region_dir/CSF_prob.nii.gz" -thr 0 "$region_dir/InnerCSF_prob.nii.gz"
fslmaths "$region_dir/anatmask_eroded_resam.nii.gz" \
  -mul "$region_dir/CSF_mask.nii.gz" -thr 0 -bin \
  "$region_dir/InnerCSF_mask.nii.gz"
fslmaths "$region_dir/anatmask_eroded_resam.nii.gz" \
  -mul "$region_dir/WM_prob.nii.gz" -thr 0 "$region_dir/InnerWM_prob.nii.gz"
fslmaths "$region_dir/anatmask_eroded_resam.nii.gz" \
  -mul "$region_dir/WM_mask.nii.gz" -thr 0 -bin \
  "$region_dir/InnerWM_mask.nii.gz"

fslmaths "$region_dir/CSF_prob.nii.gz" \
  -mul "$region_dir/anatmask_eroded_resam.nii.gz" \
  -sub "$region_dir/GM_prob.nii.gz" -fmean -thr 0 \
  "$region_dir/InnerCSF_tmp_smoothed.nii.gz"
fslmaths "$region_dir/WM_prob.nii.gz" \
  -mul "$region_dir/anatmask_eroded_resam.nii.gz" \
  -sub "$region_dir/GM_prob.nii.gz" -fmean -thr 0 \
  "$region_dir/InnerWM_tmp_smoothed.nii.gz"
fslmaths "$region_dir/InnerCSF_tmp_smoothed.nii.gz" \
  -mul "$region_dir/InnerWM_tmp_smoothed.nii.gz" -mul 4 \
  "$region_dir/Subepe_tmp_prob.nii.gz"
read -r _ subepe_max <<< "$(fslstats "$region_dir/Subepe_tmp_prob.nii.gz" -l 0.01 -r)"
fslmaths "$region_dir/Subepe_tmp_prob.nii.gz" -div "$subepe_max" \
  "$region_dir/Subepe_almost_tmp_prob.nii.gz"
fslmaths "$region_dir/Subepe_almost_tmp_prob.nii.gz" -thr 1 -bin \
  "$region_dir/Subepe_almost_tmp_mask.nii.gz"
fslmaths "$region_dir/Subepe_almost_tmp_prob.nii.gz" -uthr 1 \
  -add "$region_dir/Subepe_almost_tmp_mask.nii.gz" \
  "$region_dir/Subepe_prob.nii.gz"
fslmaths "$region_dir/Subepe_prob.nii.gz" -thrP 50 -bin \
  "$region_dir/Subepe_mask.nii.gz"

fslmaths "$region_dir/WM_prob.nii.gz" -add "$region_dir/CSF_prob.nii.gz" \
  -thr 0 "$region_dir/WMorCSF_prob.nii.gz"
fslmaths "$region_dir/WMorCSF_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/WMorCSF_mask.nii.gz"
fslmaths "$region_dir/GM_prob.nii.gz" -add "$region_dir/CSF_prob.nii.gz" \
  -thr 0 "$region_dir/GMorCSF_prob.nii.gz"
fslmaths "$region_dir/GMorCSF_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/GMorCSF_mask.nii.gz"
fslmaths "$region_dir/GM_prob.nii.gz" -add "$region_dir/WM_prob.nii.gz" \
  -sub "$region_dir/Subepe_prob.nii.gz" -thr 0 \
  "$region_dir/GMorWM_prob.nii.gz"
fslmaths "$region_dir/GMorWM_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/GMorWM_mask.nii.gz"

fslmaths "$region_dir/WMorCSF_mask.nii.gz" \
  -sub "$region_dir/WM_mask.nii.gz" -sub "$region_dir/CSF_mask.nii.gz" \
  -thr 0 -bin "$region_dir/WMandCSF_mask.nii.gz"
fslmaths "$region_dir/GMorCSF_mask.nii.gz" \
  -sub "$region_dir/GM_mask.nii.gz" -sub "$region_dir/CSF_mask.nii.gz" \
  -thr 0 -bin "$region_dir/GMandCSF_mask.nii.gz"
fslmaths "$region_dir/GMorWM_mask.nii.gz" \
  -sub "$region_dir/GM_mask.nii.gz" -sub "$region_dir/WM_mask.nii.gz" \
  -thr 0 -bin "$region_dir/GMandWM_mask.nii.gz"

fslmaths "$region_dir/WM_prob.nii.gz" -sub "$region_dir/Subepe_prob.nii.gz" \
  -thr 0 "$region_dir/WM_adj_prob.nii.gz"
fslmaths "$region_dir/WM_mask.nii.gz" -sub "$region_dir/Subepe_mask.nii.gz" \
  -thr 0 -bin "$region_dir/WM_adj_mask.nii.gz"
fslmaths "$region_dir/GMorWM_prob.nii.gz" -sub "$region_dir/GM_inv_mask.nii.gz" \
  -thr 0 -mul "$funcmask" "$region_dir/GMWMlenient_prob.nii.gz"
fslmaths "$region_dir/GMWMlenient_prob.nii.gz" -thr 0.5 \
  -add "$region_dir/GM_mask.nii.gz" -bin "$region_dir/GMWMlenient_mask.nii.gz"

fslmaths "$region_dir/GMprob_tmp_resam.nii.gz" \
  -add "$region_dir/WMprob_tmp_resam.nii.gz" \
  -add "$region_dir/CSFprob_tmp_resam.nii.gz" "$region_dir/Anatprob_tmp_resam.nii.gz"
fslmaths "$region_dir/GMprob_tmp_resam.nii.gz" \
  -add "$region_dir/WMprob_tmp_resam.nii.gz" "$region_dir/Inbrainprob_tmp_resam.nii.gz"
fslmaths "$funcmask" -sub "$region_dir/GMprob_tmp_resam.nii.gz" \
  -mul "$funcmask" -thr 0 "$region_dir/NotGM_prob.nii.gz"
fslmaths "$region_dir/NotGM_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/NotGM_mask.nii.gz"
fslmaths "$funcmask" -sub "$region_dir/GMorWM_prob.nii.gz" \
  -mul "$funcmask" -thr 0 "$region_dir/NotGMorWM_prob.nii.gz"
fslmaths "$region_dir/NotGMorWM_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/NotGMorWM_mask.nii.gz"

fslmaths "$region_dir/GMorWM_prob.nii.gz" -sub "$region_dir/Subepe_prob.nii.gz" \
  -thr 0 "$region_dir/Inbrain_prob.nii.gz"
fslmaths "$region_dir/GMorWM_prob.nii.gz" -thrP 67 -bin \
  -sub "$region_dir/Subepe_mask.nii.gz" -thr 0 -bin \
  "$region_dir/Inbrain_mask.nii.gz"
fslmaths "$region_dir/GMorWM_prob.nii.gz" -thrP 33 \
  "$region_dir/InbrainMainly_tmp_prob.nii.gz"
fslmaths "$region_dir/InbrainMainly_tmp_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/InbrainMainly_mask.nii.gz"
fslmaths "$funcmask" -sub "$region_dir/InbrainMainly_tmp_prob.nii.gz" \
  -thr 0 "$region_dir/Outbrain_prob.nii.gz"
fslmaths "$region_dir/Outbrain_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/Outbrain_mask.nii.gz"
fslmaths "$region_dir/Outbrain_prob.nii.gz" \
  -sub "$region_dir/CSF_prob.nii.gz" \
  -sub "$region_dir/Subepe_prob.nii.gz" \
  -sub "$region_dir/Edge_prob.nii.gz" \
  -sub "$region_dir/Susceptibility_prob.nii.gz" \
  -mul "$funcmask" -sub "$region_dir/anatmask_eroded_resam.nii.gz" \
  -thr 0.1 "$region_dir/OutbrainOnly_prob.nii.gz"
fslmaths "$region_dir/OutbrainOnly_prob.nii.gz" -thrP 67 -bin \
  "$region_dir/OutbrainOnly_mask.nii.gz"

shopt -s nullglob
generated=("$region_dir"/*_mask.nii.gz "$region_dir"/*_prob.nii.gz)
if [[ ${#generated[@]} -eq 0 ]]; then
  echo "No mask outputs were generated." >&2
  exit 7
fi
for source_file in "${generated[@]}"; do
  destination="$output_dir/$(basename "$source_file")"
  if [[ -e "$destination" && $overwrite -eq 0 ]]; then
    echo "Output exists; rerun with --overwrite: $destination" >&2
    exit 8
  fi
done
for source_file in "${generated[@]}"; do
  cp -f -- "$source_file" "$output_dir/$(basename "$source_file")"
done

if command -v sha256sum >/dev/null 2>&1; then
  (
    cd "$output_dir"
    sha256sum -- *_mask.nii.gz *_prob.nii.gz > COMPASS_mask_manifest.sha256
  )
fi

if [[ $keep_work -eq 1 ]]; then
  retained="$output_dir/COMPASS_mask_intermediates"
  if [[ -e "$retained" && $overwrite -eq 0 ]]; then
    echo "Intermediate directory exists; rerun with --overwrite: $retained" >&2
    exit 8
  fi
  rm -rf -- "$retained"
  mv -- "$work_dir" "$retained"
  work_dir=""
fi

echo "COMPASS tissue and artifact maps written to: $output_dir"
