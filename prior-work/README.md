# Certified subruler bounds

The order-fourteen proof uses lower bounds through thirteen marks, so the
reproduction chain includes the following work:

- Esther Notik, *Golomb rulers with real marks: the real and integer optima
  agree up to ten marks*. [arXiv:2611.22656v2](https://arxiv.org/abs/2611.22656v2)
- Vadim Genkin, *Real and integer Golomb ruler optima agree up to 12 marks*.
  [DOI 10.5281/zenodo.24458582](https://doi.org/10.5281/zenodo.24458582)
- Jongseo Park and Ara, *The minimum length of a 13-mark real Golomb ruler
  is 106: a reproducible computational proof*.
  [DOI 10.5281/zenodo.24482041](https://doi.org/10.5281/zenodo.24482041)

The file `golomb13-proof-kit.zip` in the Zenodo verification archive is the
unchanged archive from the Park and Ara record. It includes the prerequisite
files from Genkin's record. In the GitHub copy, download the same file from
the DOI record above. Its SHA-256 is
`989e0de0464f4ddecb10424c649d05ca0af94f6d238022d6275ac0ffa98b2600`.
The Park and Ara record lists CC BY 4.0 International. The included software
and prerequisite files retain their original attribution and license notices.

Check the SHA-256 before extracting the ZIP into a separate directory. From
the extracted directory run:

```sh
python3 -I -u replay_certificate.py --workers 4 --cxx g++
```

The upstream driver verifies its smaller-order inputs and replays the 4,091
thirteen-mark subtrees. The expected result is `verified_global_minimum`
with `order: 13`, `minimum: 106`, and `dependencies_replayed: true`.
A full check of this dependency and the order-fourteen replay are separate
operations. The preprint cites the published smaller-order results as premises.
