# AI Usage

## Tools and environment

| | |
|---|---|
| Editor / agent | DeepSeek Harness (agent mode) |
| Model | DeepSeek-V4.1-Flash |
| Platform | Windows 11, PowerShell |
| Viewer library | 3Dmol.js (bundled) |
| Visualization checks | Chrome / Edge, plus the page's own Export PNG |

## What was AI-generated

Almost all of the code was written with an AI agent, and this is documented deliberately
rather than hidden. Concretely:

- `prep/clean_pdb.py`, `prep/build_data.py`, `prep/build_site.py` — written by the agent,
  reviewed and run line by line, with the printed counts checked against hand-computed
  expectations.
- `src/index.html` — the HTML/CSS/JS. The layout, palette and interaction ideas were chosen
  through back-and-forth, but every line was typed by the agent.
- `README.md` — structure and prose drafted by the agent from the work actually performed.

## What was human

- Deciding the two things that actually shape the tool: the deep-navy + single-accent visual
  direction, and the "three meaning-bearing colours, glow only on the active control" rule.
- Every visual acceptance check — the agent cannot open a browser, so each iteration was
  verified by a human looking at the rendered page and reporting what was wrong.
- Judging the biological plausibility of the contact lists (see below).
- This file, and the final read-through of the code before submission.

## Pitfalls encountered

These are recorded because they are the parts that took real time.

1. **`1BRS` has six chains, not two.** The task sheet says "retain chains A and D", but the
   file contains three copies of the complex plus crystal contacts. Inspecting chain-by-chain
   atom counts and pairwise inter-chain distances showed A–D is the genuine interface (565
   atom pairs within 5 Å, minimum 2.50 Å), while A–B is only packing. Keeping all six would
   have drawn the same interface three times.
2. **`1EMA` contains selenomethionine.** `MSE` appears as HETATM, so a naive "drop all
   HETATM except the ligand" filter deletes four residues out of the protein chain. Renaming
   MSE → MET and SE → SD keeps the chain intact.
3. **The molecule rendered but was invisible while the labels still showed.** The first dark
   theme set a transparent WebGL background (`backgroundAlpha: 0`) so a CSS backdrop could
   show through; on this machine that left only the label sprites visible. Fixed by returning
   to an opaque canvas background and moving the grid and vignette to CSS overlays that are
   masked out in the centre, so they can never be drawn over the molecule. Label drawing and
   contact highlighting are now wrapped in `try/catch` as well, so a labelling error can no
   longer take the structure down with it.
4. **A missing DOM node crashed the whole render.** An edit removed `<div id="info">`, and
   `paintChrome()` threw on `null.innerHTML` — which killed `render()` silently. A small
   static check (every `getElementById` target must exist in the HTML) now runs before each
   build, and it caught this one.

## Most effective prompts

- "Read these three PDB files and tell me what is actually in them — chains, HETATM residue
  names, waters — before proposing any filtering." Forcing inspection *before* filtering is
  what surfaced the MSE and the six-chain problem.
- "Compute the contact residues with a 5 Å heavy-atom cutoff and print them with the minimum
  distance, so I can sanity-check the list against the literature." The printed distances made
  the result reviewable: `LYS721`, `MET769`, `ARG96`, `GLU222` appearing where they should is
  the reason I trust the rest of the list.
- "Bundle everything into one file and then prove there is no remaining `src=`, no `href=` and
  no runtime fetch." Making the build script assert its own success is cheaper than manual
  checking.
