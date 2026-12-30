# Stage 06 on your own machine

You chose to run the protein embeddings on your own computer. This is everything needed.
Two files travel together: `embed_proteomes_local.py` and `assemblies.json`. Put them in
the same folder.

Your machine is Windows and already has miniforge, so the commands below use conda.

## 0. Do you have an NVIDIA GPU?

In a terminal:

    nvidia-smi

If that prints a table with a GPU name and a memory figure, you have one, and the whole
pass takes one to three hours. If it says the command is not recognised, there is no
usable GPU and the pass takes most of a day — still fine, because the script is
resumable and you can stop it with Ctrl-C and start it again.

## 1. Environment

    conda create -n microtox python=3.11 -y
    conda activate microtox

With a GPU:

    pip install torch --index-url https://download.pytorch.org/whl/cu124
    pip install transformers numpy

Without a GPU:

    pip install torch transformers numpy

## 2. The three reference genomes first

These three carry all 82 resolved reference pairs, so they are the whole protein-level
benchmark. Do them first and we will know within an hour whether the model's attention
finds the right enzymes at all, before you commit a night to the other 61.

    python embed_proteomes_local.py --assemblies assemblies.json --out embeddings ^
      --only GCF_000011065.1 --only GCF_013009555.1 --only GCF_010509075.1

(`^` continues the line in the Windows command prompt. In PowerShell use a backtick,
or just put it all on one line.)

That is about 11,400 proteins. The script prints a running estimate after the first
genome, so you will know what you are in for within minutes.

## 3. Then the rest

    python embed_proteomes_local.py --assemblies assemblies.json --out embeddings

It skips every genome already in `embeddings`, so nothing is recomputed. All 64 genomes
come to 226,635 proteins.

When it finishes it writes `embeddings\DONE`. A run started with `--limit` writes
`PARTIAL` instead, so a half-finished set can never be mistaken for a complete one.

## 4. Send it back

Zip the `embeddings` folder and upload it to the project files, or connect that folder
to this thread. The folder is about 450 MB. Stages 07 and 08 — training the model and
scoring it against both reference sets — then run in minutes, here, with no GPU.

## If something goes wrong

* **Out of GPU memory.** Add `--max-tokens 4096`. It will be slower and will not change
  any number it produces.
* **A download fails.** Re-run the same command. Proteomes are cached in `proteomes` and
  finished genomes in `embeddings`; it picks up where it stopped.
* **It is far slower than the estimate.** Run the three reference genomes only, send
  those, and we will report the protein-level benchmark from them alone and say plainly
  in the paper that the trained model used three genomes.

## One thing to know before you run it

I could not test this script end to end in the cloud container: loading ESM-C runs model
code downloaded from Hugging Face, and auto mode blocked that here. The script is
syntax-checked, its pooling and batching logic match the model's own config, and stages
07 and 08 verify the shape of everything it writes — but the first real execution will be
on your machine. If it fails in the first minute, send me the error text and it will be
a small fix.
