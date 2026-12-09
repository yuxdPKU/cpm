# CPM voxel QA

Run from `/sphenix/u/xyu3/workarea/cpm/jobB/plot/qa` with the normal sPHENIX environment.
New preparation uses the current `../../../module/CPMReconstructionHelper.cc` directly;
use ROOT ACLiC (`.C+`) for this macro. No changes to the CPM module or Job A are required.

## Input and preparation

Use Job A `*_CPMVoxelContainer.root` files containing `cpm_qa_records` and
`cpm_metadata`, or a text list of those files. The ordinary `*_qa.root` files are
not the input. Keep USEMMStrue and USEMMSfalse in separate lists.

A one-file/list smoke test (at most two files):

```bash
root -l -b -q 'prepare_cpm_voxel_qa.C+("../../list/list_run79516_CPM_data_reco_FITacts_USEMMSfalse.txt","CPM_qa_smoke.root",0.2,false,"helix",500000,2)'
```

A full list:

```bash
root -l -b -q 'prepare_cpm_voxel_qa.C+("../../list/list_run79516_CPM_data_reco_FITacts_USEMMSfalse.txt","CPM_voxel_qa.root")'
```

Choose a new output filename; existing files are not overwritten. The default map is unweighted; set
argument 4 to `true` for the production `1/(pT+ * pT-)` weight.

Defaults: minimum pT 0.5 GeV/c, at least two records per charge, opposite-charge
batches of up to ten records per charge, helix solver, Bz 1.4 T, minimum sin(angle)
1e-4, maximum absolute path 5 cm, maximum midpoint distance 5 cm, no line fallback.
Identity deduplication, closest-offset selection and FNV sorting reuse production
rules. Exact reproduction of an existing map additionally needs the same file
order, chunk size and options. QA is recomputed from Job A, not copied from a B3 map.

## Output and voxel plots

The ROOT file contains guarded TH3s with the standard names:

- `hentries_{posz,negz}`: accepted pair counts at the base DCA cut.
- `hIntDistortionR_{posz,negz}`: mean radial displacement, cm.
- `hIntDistortionP_{posz,negz}`: mean angular displacement, radians.
- `hIntDistortionZ_{posz,negz}`: mean z displacement, cm.

These are the standard R/P/Z inputs to `prepare_1D_plot.C`; no radial component
selector is needed. Use hentries to mask empty bins. Pair correlations have not
been estimated: TH3 bin errors are explicitly zero, not independent-pair errors.

Per-voxel objects are saved under `Voxels/posz/P22_R6_Z3` etc. Indices are ROOT
one-based **guarded TH3** indices. For this 36x16x80 native grid, phi=3.5, R=35,
z=5 corresponds to posz P22/R6/Z3, not the unguarded native index.

```bash
root -l -b -q 'draw_cpm_voxel_qa.C("CPM_voxel_qa.root",22,6,3,"posz","figures/voxel_P22_R6_Z3.pdf")'
```

Omit the last argument to draw without saving an image. Preparation saves ROOT
objects only; it does not create an image for every voxel/pair. The nine panels
show raw and pT-weighted displacement distributions with the map value, dR versus
input crossing angle and DCA, candidate DCA, weight, DCA-cut scan, and selected
cluster-z minus state-z. Means, RMS, coordinates and counts are annotated.
Histogram under/overflow bins are retained; visible DCA range follows the largest
scan threshold. Candidate counts include the geometrically invalid candidates;
the DCA histogram and scans use only geometrically valid ones.

## DCA scans and limited geometry examples

Argument 8 is the DCA threshold vector, default `{.05,.1,.2,.3,.5}` cm; the base
threshold is also included. Recompute the same candidates once without a tight
DCA cut, retain the other geometry cuts, and accumulate every requested threshold.
This permits tightening and loosening the Job B DCA cut using these raw Job A
records. Already accepted B1 pair files would only permit tightening. TPOT, pT
and other Job A sample selections cannot be undone by this scan.

`scan_dR`, `scan_dPhi`, `scan_dZ` and `scan_entries` are saved per voxel. The scan
plot converts dPhi to r*dPhi in cm. Its bars are the pair-distribution RMS,
**not** statistical errors on the map mean. Track sharing requires event-level
resampling for a meaningful map uncertainty.

By default every voxel with at least one accepted pair stores one example: the
first pair passing the base DCA and geometry cuts. A single indexed TTree,
`geometry_examples`, saves double-precision origins, momenta, charges, voxel
center, solved closest points, paths, DCA and solver information. No sampled
curves are stored. `draw_cpm_geometry.C` reconstructs 101 samples using the saved
uniform-Bz evaluator version and parameters; it does not solve the crossing again.
Example number is 0. Voxels with no accepted pair have no example.

Argument 13 (`allVoxelGeometry`) defaults to true. Set it to false to restrict
storage to the coordinates in argument 9. The drawing macro also reads older
files containing `Geometry0/1/2` graphs.

```bash
root -l -b -q 'draw_cpm_geometry.C("CPM_voxel_qa.root",22,6,3,"posz",0,"figures/geometry.pdf")'
```

The actual translated helix/line is projected onto local radial/tangential and
radial/z planes. Closest points, midpoint, voxel center, DCA, input angle, paths
and pass/fail status are displayed. This does not generate plots for every pair.

## Time and memory

Only the 26 required branches are read. Compact records are retained for one
chunk; whole files are included before a 500000-record flush, matching production
chunk boundaries. Pair data are reduced immediately into fixed-size histograms
and sums; no all-pair vectors or full custom voxel-container objects are retained.
The accumulated QA size depends on occupied voxels, not total input events.
Histograms are released voxel by voxel when writing, to limit the serialization peak.

Argument 10 is retained only for compatibility with older macro calls and is ignored.
There is no software RSS cutoff. MemoryDiagnostics logs process RSS, node memory
availability and cgroup usage/limits when available; low-memory conditions only
produce warnings. Allocation failures report this context before propagating.
A kernel SIGKILL cannot be caught by the macro; use Condor's hold reason and logs.

`run.sh` now takes histogram bins, input, output, DCA, weighting, solver and chunk
records (seven arguments). It initializes the public sPHENIX environment explicitly.
RSS and runtime-timeout options have been removed; Condor manages job resources.
The submit file requests 3000 MB and one CPU, uses the shared working directory,
and keeps stdout/stderr in `log/`, with the site-required event log in `/tmp`. Smaller histogram bins reduce QA
storage/display resolution without changing map means. Changing chunk boundaries
also changes pair selection and thus the map.

Validation artifacts and logs are under `tests/`: known-midpoint and nontrivial
DCA/deduplication tests, real USEMMSfalse/true input checks, and sample QA images.

## Updating the production file

`run.sh` uses `run_cpm_qa_job.py` to prepare a unique temporary ROOT file in the
output directory. `CheckCPMGeometryTree.C` validates map presence, example coverage,
index and row contents before an atomic replacement of the requested output.
The existing ROOT file remains available until this succeeds. Failure removes only
the temporary file from that invocation. Condor owns the runtime and memory limits.

```bash
condor_submit condor.job
```
