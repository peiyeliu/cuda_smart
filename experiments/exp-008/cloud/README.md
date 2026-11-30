# cuda_smart cloud validation (exp-008 v3, re-run): steps for the person who runs it

**Bundle to upload:** `data/exp008/cuda_smart_cloud_2eed368725.tar.gz` (897,607,324 bytes), with
`data/exp008/cuda_smart_cloud_2eed368725.tar.gz.sha256`
(SHA-256 `af8d64d730f7eebdf6111d987857658e547c9df2c35012fd3321c7084756d630`).
**Run command on the pod:** `bash run_validation.sh --vcpus N` (N = the vCPU number on the pod page, e.g. 28).
(Do not use the older bundle of the first run, now in `data/exp008/run1/`.)

One rented data-centre GPU, one command, one result file. The script logs in to nothing and asks for nothing.
**Do not send the project any account name, key, token, IP address or billing page.** Only the result file (step 5), the
billed amount, and the provider, GPU model and region.

## Cost limits (plan v3, approved 2026-11-30)
- *[cost details omitted in the public copy]* Basis: the local dry run took **46 minutes** restricted to
  8 cores of a laptop (job exp-008-20261130-110148-x4mq: build and tests 5.5 min, gate and calibration 3 min, matching
  session 9 min, end-to-end session 29 min). The speed of a rented pod's vCPUs is not known in advance.
- **Uptime limit: 5 hours** from pod start. If the script has not finished 3.5 h after you started it, or the pod has
  been up 4.5 h: terminate and report. Never leave a pod running while waiting for an answer from the project.
- *[cost details omitted in the public copy]* Do not book a pod whose price would
  pass the cap in 5 hours. If it stops at a step whose name starts with S0, S1, S2 or S3: download the result file,
  terminate, report (a restart on the same pod is allowed only for a fixable S0/S1 problem such as disk or upload).
- *[cost details omitted in the public copy]*

## 1. Book the pod (RunPod, GPU Pod, on demand or spot)
- **One H100** (the same as the first run, H100 SXM 80 GB, if available; else H100 PCIe; no other GPU model). A
  dedicated-CPU or "secure" pod is preferred if offered at a similar price; tell the <coordinator> which kind it was.
- At least **16 vCPUs, 64 GB RAM, 60 GB disk** (container or volume disk). **Note the vCPU number on the pod page.**
- A Linux x86-64 image that has the **CUDA toolkit 12.4 or newer** (the compiler `nvcc`, not only the driver), with
  `g++`, `make`, `curl`, `tar`, `bzip2`. In the pod, check: `nvcc --version` and `g++ --version`. If `nvcc` is missing,
  use an image with the full CUDA toolkit (for example an NVIDIA `cuda:12.x-devel` image).
- The pod needs outgoing internet for public downloads (micro.mamba.pm, conda.anaconda.org, pypi.org, github.com).

## 2. Copy the bundle to the pod
Copy `cuda_smart_cloud_2eed368725.tar.gz` (898 MB; unpacks to 8 GB) and its `.sha256` file (on the research machine:
`data/exp008/`) to the pod, with
any transfer the provider offers (for example `scp`, or `runpodctl send` / `receive`). Put them on the large disk.

## 3. Check and unpack
```bash
sha256sum -c cuda_smart_cloud_2eed368725.tar.gz.sha256      # must print: OK
tar -xzf cuda_smart_cloud_2eed368725.tar.gz
cd cuda_smart_cloud_2eed368725/
```

## 4. Run
```bash
tmux new -s run          # optional: keeps running if your connection drops
bash run_validation.sh --vcpus N      # N = the vCPU number shown on the pod page (required)
```
The script prints `usable cores U = ...`: the smallest of N, the CPU affinity and the container CPU quota. All thread and
process counts of the timed parts are U. A short calibration then checks U; if it fails, the exactness steps still run
but the CPU-engine time and the end-to-end session are skipped (the end of the output says so: report it).
It prints `== <step>` when a step starts and, when it ends, its seconds and the time since the start: S0 checks, S1
environments and builds, S2 tests, S3 exactness gate, S3b calibration, S4 matching-stage session, S5 end-to-end session,
S6 packaging. Success ends with `final status: complete`. 3 skipped tests (data not shipped) are expected. It stops by
itself after 3 h and packages what exists.
If `nvcc` is not found: `NVCC=/path/to/nvcc bash run_validation.sh --vcpus N`.

## 5. Download the result, check it, TERMINATE immediately
The last lines print `DOWNLOAD THIS FILE: .../cuda_smart_cloud_results_<time>.tar.gz` and its SHA-256. Download it
(also after a failure). On your own computer run `sha256sum <downloaded file>` and compare with the line the pod
printed; **as soon as they match, terminate (not stop) the pod immediately**. *[cost details omitted in the public copy]*

## What is in the bundle
Source of one commit (`BUNDLE_COMMIT`), conda and pip package lists, processed ChEMBL 36 data (CC BY-SA 3.0, see
`NOTICE.txt`), reference results, and `SHA256SUMS` (checked at the start). No personal data, no credentials. The result
file contains logs, timings, GPU and CPU descriptions (serial numbers, UUIDs, host name and IPv4 addresses removed).
