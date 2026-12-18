# EP / centrality scientific figures

The ten PDFs in `plots/` use saved count-based CF metrics only. The preparation script checks common EP8 curves against the independent EP8 plane extraction and the latest He4-Y inclusive result. It writes tab-separated numerical tables and records SHA256 input fingerprints in `figure_data_manifest.json`.

- `prepare_figure_data.py`: Python stdlib extraction, raw-count window ratios and matching checks.
- `DrawEPReport.C`: ROOT5-native vector figures, no event loop or project-library modification.
- `validate_figures.py`: Ghostscript full one-page decode/render with `-dUseCropBox`, final file SHA256 and immutable-source checks.
- `figure_artifacts.json`: final ten-PDF proof plus representative visual review.
- `figure_previews/`: CropBox-based PNGs for the report reviewer.

Run from the repository root:

```sh
python3 rootfile/lambda_ep_centrality_report_20261122_001/prepare_figure_data.py
bash script/singularity_root_batch.sh config/mainconf/main_auau3p85_anaFemtoLambda_4He_tree_he4YLab8_mix100.yaml root4star -l -b -q 'rootfile/lambda_ep_centrality_report_20261122_001/DrawEPReport.C+("/gpfs/mnt/gpfs01/star/pwg/yichikawa/git_STAR_3/star-analyzer/rootfile/lambda_ep_centrality_report_20261122_001")'
python3 rootfile/lambda_ep_centrality_report_20261122_001/validate_figures.py
```

The high-k CF panels show 0.5--1.0 GeV/c and fixed-alpha count errors. The vertical range expands per panel to retain every point/errorbar. All heatmaps show the integrated-count ratio over [0.6,1.0), using normalization [0.4,0.5); colors are symmetric about CF=1, and NA means that normalization is unavailable. The He4Y columns run from low to high physical laboratory rapidity over [-1,0), with widths0.25 /0.125. EP8 plane labels use nominal 45-degree angle intervals; the original Float_t bin definition remains in the source metrics.

ROOT records an A4 MediaBox but a canvas-shaped CropBox plus Rotate90. XeLaTeX uses the CropBox; Ghostscript previews must use `-dUseCropBox` to display the same shape.
