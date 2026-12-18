#!/usr/bin/env python3
"""Run RhoFold+ on one sequence, on CPU, without the Amber-relaxation import.

RhoFold's own inference.py imports simtk/OpenMM at module level, which is only
needed for the optional relaxation step, so this is the same pipeline with that
import left out.

Setup (once; ~3.5 GB of downloads, none of it committed here):

    python3 -m venv rfenv
    rfenv/bin/pip install torch matplotlib biopython python-box dm-tree \
        ml_collections einops huggingface_hub scipy
    git clone --depth 1 https://github.com/ml4bio/RhoFold.git
    HF_HUB_DISABLE_XET=1 rfenv/bin/python -c "from huggingface_hub import \
        hf_hub_download as d; d(repo_id='cuhkaih/rhofold', \
        filename='rhofold_pretrained_params.pt', local_dir='RhoFold/pretrained')"

Then, from inside the RhoFold checkout:

    OMP_NUM_THREADS=4 ../rfenv/bin/python rhofold_infer.py \
        <input.fasta> <output_dir> ./pretrained/rhofold_pretrained_params.pt

Single-sequence mode (no MSA): RhoFold's MSA stage BLASTs nt and RNAcentral,
which are tens of gigabytes.  387 nt takes about 18 minutes on 4 CPU cores and
peaks around 11 GB of RAM.
"""
import logging
import os
import sys

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rhofold.rhofold import RhoFold                     # noqa: E402
from rhofold.config import rhofold_config               # noqa: E402
from rhofold.utils import save_ss2ct, timing            # noqa: E402
from rhofold.utils.alphabet import get_features         # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
log = logging.getLogger("rhofold")
fas, outdir, ckpt = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(outdir, exist_ok=True)
torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "4")))

log.info("building model")
model = RhoFold(rhofold_config)
model.load_state_dict(torch.load(ckpt, map_location="cpu")["model"])
model.eval()

with torch.no_grad():
    d = get_features(fas, fas)          # single-sequence mode: a3m = the fasta
    with timing("RhoFold inference", logger=log):
        out = model(tokens=d["tokens"], rna_fm_tokens=d["rna_fm_tokens"],
                    seq=d["seq"])[-1]
    ss = torch.sigmoid(out["ss"][0, 0]).data.cpu().numpy()
    save_ss2ct(ss, d["seq"], f"{outdir}/ss.ct", threshold=0.5)
    np.savez_compressed(f"{outdir}/results.npz", ss_prob_map=ss,
                        plddt=out["plddt"][0].data.cpu().numpy())
    model.structure_module.converter.export_pdb_file(
        d["seq"], out["cord_tns_pred"][-1].squeeze(0).data.cpu().numpy(),
        path=f"{outdir}/unrelaxed_model.pdb", chain_id=None,
        confidence=out["plddt"][0].data.cpu().numpy(), logger=log)
log.info("done")
