# Adding StrainQC-nf v0.3.0 next to an existing v0.2.1 deployment (Seqera + Azure)

v0.3.0 adds long-read support (Oxford Nanopore and PacBio HiFi: Clair3 small variants and
Sniffles2 structural variants). These steps install it **side by side** with a running v0.2.1
setup: a second Launchpad entry and a second web app on the same VM. Nothing in the existing
setup is changed, so it keeps working throughout, and removing v0.3.0 again is a matter of
deleting what is added here (see "Rolling back").

Placeholders: `<vm>` = the VM's address, `<storage>` = the storage account, `<container>` = the
blob container mounted on the VM. Paths below assume the layout used for v0.2.1: the container
mounted at `~/StrainQC`, the v0.2.1 launcher on `127.0.0.1:8000`, nginx on `127.0.0.1:8080`.

| | v0.2.1 (unchanged) | v0.3.0 (new) |
|---|---|---|
| Launchpad entry | existing, revision `v0.2.1` | new, revision `v0.3.0` |
| Code on the VM | `~/StrainQC-nf` | `~/StrainQC-nf-v0.3.0` |
| Launcher (backend) | `127.0.0.1:8000` | `127.0.0.1:8001` |
| Web app (nginx) | `127.0.0.1:8080` | `127.0.0.1:8081` |
| App data (on the blob mount) | `~/StrainQC/app` | `~/StrainQC/app-v0.3` |
| Settings file | `~/.config/strainqc/launcher.env` | `~/.config/strainqc/launcher-v0.3.env` |
| Job list (local disk) | `~/strainqc_state/seqera_jobs.json` | `~/strainqc_state_v0.3/seqera_jobs.json` |

## 1. Seqera: a second Launchpad entry

Add a new pipeline in the same workspace (do not edit the v0.2.1 one):

- **Name:** `StrainQC-nf v0.3.0`
- **Pipeline to launch:** `https://github.com/Digibio-UT/StrainQC-nf` (public, no credential needed)
- **Revision:** `v0.3.0`
- **Config profiles:** `azure`
- **Compute environment and work directory:** the same as the v0.2.1 entry.
- **Pipeline parameters:** copy them from the v0.2.1 entry (e.g. `kraken2_db`, `mash_db`,
  `max_cpus`, `max_memory`). Nothing new is required.

Images: v0.3.0 pulls `ghcr.io/digibio-ut/strainqc:0.3.0` for short reads and
`ghcr.io/digibio-ut/strainqc-longread:0.3.0` for long reads. Both are public. If Batch nodes may only
pull from your own registry, mirror both and set `strainqc_container` /
`strainqc_longread_container`.

Resources: the largest long-read step (Clair3) asks for 8 CPUs / 32 GB, which fits the
16 vCPU / 64 GB pool used for v0.2.1. With a smaller pool, lower `max_cpus` / `max_memory`.

**Check it:** launch the new entry once with profiles `test,azure`. It should finish in a few
minutes with one SNP at `CHR1:1000` (see `assets/test/EXPECTED.md`). Write down the new
entry's **pipeline id** (in its URL); step 2 needs it.

## 2. VM: a second launcher on port 8001

```bash
cd ~
git clone --branch v0.3.0 https://github.com/Digibio-UT/StrainQC-nf.git StrainQC-nf-v0.3.0
cd StrainQC-nf-v0.3.0/launcher
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
mkdir -p ~/StrainQC/app-v0.3 ~/strainqc_state_v0.3
cp -r ~/StrainQC/app/references ~/StrainQC/app-v0.3/   # optional: reuse uploaded references
```

Create `~/.config/strainqc/launcher-v0.3.env` (copy `launcher.env` and change the marked lines):

```bash
export STRAINQC_LAUNCH_MODE=seqera
export SEQERA_WORKSPACE_ID=<same as v0.2.1>
export SEQERA_PIPELINE_ID=<id of the NEW v0.3.0 Launchpad entry>        # changed
export STRAINQC_DATA_DIR=$HOME/StrainQC/app-v0.3                        # changed
export STRAINQC_SEQERA_JOBS_FILE=$HOME/strainqc_state_v0.3/seqera_jobs.json   # changed
export STRAINQC_STORAGE_PATH_MAP="$HOME/StrainQC=az://<container>"     # same as v0.2.1
```

The Seqera token file (`~/.config/strainqc/seqera.env`) is shared with v0.2.1; nothing changes there.

Start it in its own tmux session:

```bash
tmux new -d -s strainqc-v03 'cd ~/StrainQC-nf-v0.3.0/launcher && \
  source ~/.config/strainqc/seqera.env && source ~/.config/strainqc/launcher-v0.3.env && \
  .venv/bin/uvicorn app.main:app --host 127.0.0.1 --port 8001'
curl -s http://127.0.0.1:8001/      # answers {"message": "StrainQC-nf launcher", "pipeline_dir": ".../StrainQC-nf-v0.3.0"}
```

`--host 127.0.0.1` keeps it reachable only from the VM itself, as for v0.2.1.

## 3. VM: the v0.3.0 web app on port 8081

Build the frontend from the tag on any machine with Node 20+ and copy it to the VM:

```bash
git clone --branch v0.3.0 https://github.com/Digibio-UT/StrainQC-nf.git && cd StrainQC-nf/frontend
npm ci && npm run build
scp -r dist <user>@<vm>:~/strainqc_web_v0.3/
```

On the VM, add a second nginx site by copying the existing one:

```bash
sudo cp /etc/nginx/sites-available/strainqc /etc/nginx/sites-available/strainqc-v0.3
sudo sed -i -e 's/127.0.0.1:8080/127.0.0.1:8081/' \
            -e 's#127.0.0.1:8000#127.0.0.1:8001#g' \
            -e 's#strainqc_web/dist#strainqc_web_v0.3/dist#' \
            /etc/nginx/sites-available/strainqc-v0.3
grep -n "listen\|root\|proxy_pass" /etc/nginx/sites-available/strainqc-v0.3   # check all three changed
sudo ln -s /etc/nginx/sites-available/strainqc-v0.3 /etc/nginx/sites-enabled/
sudo nginx -t && sudo systemctl reload nginx
```

`nginx -t` checks the configuration before the reload, so a mistake cannot take down the
v0.2.1 site on 8080.

Users open it like the current app, with port 8081:

```bash
ssh -N -L 8081:127.0.0.1:8081 <user>@<vm>      # then open http://localhost:8081
```

## 4. First test runs

Test reads (we provide them; upload to `<container>/test_data/`):

| File | Platform | Size | Reference |
|---|---|---|---|
| `MG1655_ONT_R10_30x.fastq.gz` | Nanopore | 109 MB | E. coli K-12 MG1655 (`U00096.3.gbk`) |
| `MG1655_PacBio_HiFi_30x.fastq.gz` | PacBio HiFi | 140 MB | E. coli K-12 MG1655 |
| `S288C_FCM081_ONT_R10_30x.fastq.gz` | Nanopore | 297 MB | S. cerevisiae S288C R64 |
| `S288C_FCM081_PacBio_HiFi_30x.fastq.gz` | PacBio HiFi | 123 MB | S. cerevisiae S288C R64 |

The yeast reads carry 2,500 planted SNPs, 500 indels and 11 structural variants. On the UT HPC,
v0.3.0 found all SNPs with no false calls (HiFi 2500/2500, ONT 2499/2500) and all 11 SVs.

Checklist, in the v0.3.0 app (`http://localhost:8081`):

1. **Short reads still work:** submit an E. coli Illumina job used before with v0.2.1. The
   mutation list should be the same as in the v0.2.1 app. Only the Kraken2 percentages change:
   they are now % of all reads instead of % of unmapped reads.
2. **Nanopore:** open the "Long reads" tab, choose Oxford Nanopore (R10.4.1), upload the E. coli ONT file, reference
   `U00096.3.gbk`. Expect a completed job with Clair3 small variants and Sniffles2 SVs.
3. **PacBio HiFi:** the same with PacBio HiFi and the HiFi file.
4. Each job also appears in Seqera under the **v0.3.0** Launchpad entry, so failures can be
   read there (task logs, resources).

## Rolling back

v0.3.0 only adds things, so removing it leaves v0.2.1 as before:

```bash
sudo rm /etc/nginx/sites-enabled/strainqc-v0.3 && sudo nginx -t && sudo systemctl reload nginx
tmux kill-session -t strainqc-v03
```

Then delete the v0.3.0 Launchpad entry in Seqera if wanted. Results already in
`~/StrainQC/app-v0.3` stay in storage.

## Later: switching over

Once v0.3.0 has been tested, either keep both, or point the 8080 site at v0.3.0 and retire
v0.2.1. v0.3.0 reads v0.2.1 results, so old jobs can be shown by copying or linking
their `results/<job>` folders into `~/StrainQC/app-v0.3/results/`.
