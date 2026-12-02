# Total dominator coloring of hypercubes

Reproducibility companion to *The exact gap between total dominator coloring and total domination in hypercubes*. A total dominator coloring is a proper vertex coloring in which the open neighborhood of every vertex contains an entire color class.

The manuscript proves that the total dominator chromatic number of the binary hypercube is exactly two greater than its total domination number for every dimension at least four. The calculations here provide finite witnesses and independent checks of small cases. The theorem for arbitrary dimension is established in the manuscript.

## Reproduce the results

Use Python 3.10 or later. All imports are from the standard library. Run these commands from the repository directory.

```sh
python verify.py --check
```

The check regenerates the data and compares the output with the committed [results.json](results.json). To write a separate output file, run the following command.

```sh
python verify.py > regenerated.json
```

Every vertex is stored as the unsigned integer represented by its binary word. Bit positions start at zero. Two vertices are adjacent exactly when their labels differ in one bit. All enumerations use integer arithmetic and fixed inputs.

## Results

| Dimension | Total domination number | Total dominator chromatic number | Basis for the chromatic number |
| ---: | ---: | ---: | --- |
| 1 | 2 | 2 | Direct coloring enumeration |
| 2 | 2 | 2 | Direct coloring enumeration |
| 3 | 4 | 4 | Direct coloring enumeration |
| 4 | 4 | 6 | Direct coloring enumeration |
| 5 | 8 | 10 | Independent enumeration of active color classes |
| 6 | 14 | 16 | Manuscript theorem and published domination number |
| 7 | 24 | 26 | Manuscript theorem and published domination number |
| 8 | 32 | 34 | Manuscript theorem and published domination number |
| 9 | 64 | 66 | Manuscript theorem and published domination number |

The total domination numbers follow from the prism identity and the published ordinary domination numbers. The program constructs witnesses for dimensions 4 through 9 and also a 384-vertex total dominating set in dimension 12. The latter is an upper bound. [Azarija, Henning and Klavžar, Theorem 1 and Table 1](https://doi.org/10.37236/6288)

## What the verifier checks

- **Dimensions 1 through 4.** A backtracking search enumerates proper color partitions up to renaming the colors. Once the color budget is exhausted, a branch can be discarded if a vertex cannot see any current class in its neighborhood. Adding vertices to existing classes can only remove witnesses. The code checks the first optimal coloring separately against the definition.
- **Dimension 5.** Call a class active when it has a common neighbor. All its members then lie on one parity side. Each side requires at least four active classes to witness the 16 opposite vertices because an active class has at most five witnesses. With at most nine colors, either one parity side must be partitioned into four active classes, or the two sides each use four active classes and their leftovers must form one independent class. The program enumerates every possible union of four disjoint active classes witnessing the opposite side. It finds 40 unions on each side, all with four vertices, and zero compatible pairs of leftovers. It also checks a ten-color witness.
- **Exceptional dimension 6.** The proof considers a possible independent color class of size at least 30. The program splits the cube into the 32 edges parallel to its last coordinate. At most two fibers can be empty. It enumerates all choices of empty fibers and both possible alternating endpoint choices in the remaining connected graph. It verifies that every resulting independent set lies on a single parity side.
- **Covering codes.** The output lists all words of radius-one covers at lengths 3, 4, 5, 6, 7, 8 and 11. The verifier checks the union of the closed Hamming balls and checks total domination after adjoining one binary coordinate. For length 11, six cyclic starter blocks yield a Steiner system on 11 points. The code checks that every four-subset occurs once, applies the construction of Cohen, Lobstein and Sloane, and checks all 2,048 vertices against the 192 codewords. [Cohen, Lobstein and Sloane, §II and equation (34)](https://neilsloane.com/doc/Me127.pdf)
- **Dimension lifting.** For each source dimension from 4 through 8, the program constructs both lifts from the proof, into dimensions $2d$ and $2d+1$, and verifies open-neighborhood coverage at every target vertex. It evaluates the normalized upper bound $(d+1)|S|/2^d$ on the eight initial dimensions 8 through 15 and propagates the arithmetic through dimension 64 using rational numbers.

## Published question

The main theorem implies Conjecture 6.1 of A. P. Kazemi for all dimensions of the form $2^r+1$ with $r\ge 2$. [Kazemi, *Contributions to Mathematics* 13 (2026), 1–10](https://doi.org/10.47443/cm.2025.102)
