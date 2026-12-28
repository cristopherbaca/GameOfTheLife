# Conway's Game of Life

## Contents

1. [The rules and the program](#1-the-rules-and-the-program)
2. [Formal model](#2-formal-model)
3. [Counting neighbours: shifts, convolution and Fourier](#3-counting-neighbours-shifts-convolution-and-fourier)
4. [The rule as algebra](#4-the-rule-as-algebra)
5. [Determinism](#5-determinism)
6. [Every game ends in a cycle](#6-every-game-ends-in-a-cycle)
7. [Irreversibility and Gardens of Eden](#7-irreversibility-and-gardens-of-eden)
8. [Sensitivity: what happens if one cell changes?](#8-sensitivity-what-happens-if-one-cell-changes)
9. [Symmetries, spaceships and the torus](#9-symmetries-spaceships-and-the-torus)
10. [Random starts: density dynamics](#10-random-starts-density-dynamics)
11. [Computability and complexity](#11-computability-and-complexity)
12. [Other maths in the code](#12-other-maths-in-the-code)
13. [Pattern catalogue](#13-pattern-catalogue)
14. [Reproducing the experiments](#14-reproducing-the-experiments)
15. [References](#15-references)

## 1. The rules and the program

Every cell is alive (1) or dead (0). Each generation is computed for all cells at once from the 8 surrounding cells (the **Moore neighbourhood**):

| Cell now | Live neighbours | Cell next |
|---|---|---|
| alive | 2 or 3 | alive (survival) |
| alive | anything else | dead (loneliness or overcrowding) |
| dead | exactly 3 | alive (birth) |
| dead | anything else | dead |

This rule is written **B3/S23** (Birth on 3, Survival on 2 or 3).

**Install and run**

You need Python 3.10 or later. The program uses [pygame-ce](https://pyga.me), the community edition of pygame. If the original `pygame` is installed in the same environment, uninstall it first, because both use the same module name.

```
python3 -m venv .venv
source .venv/bin/activate        # on Windows: .venv\Scripts\activate
pip install numpy pygame-ce
python main.py
```

**Controls**

| Input | Action |
|---|---|
| `Space` | Pause or run |
| `Up` / `Down` | Change the speed (1 to 60 generations per second) |
| `N` | Advance one generation (while paused) |
| `R` | Random board (while paused) |
| `E` | Erase (while paused) |
| Left click | Toggle a cell (while paused) |
| Left drag | Draw, or erase if the drag starts on a live cell (while paused) |
| `1` to `5` | Place a pattern at the cursor (while paused): glider, lightweight spaceship, R-pentomino, acorn, diehard |

The title bar shows the generation, the number of live cells and the speed. The window can also be resized.

---

## 2. Formal model

### 2.1 Board, topology and state space

The board has $m$ rows and $n$ columns (we assume $m,n\ge3$, so that the 8 neighbours of a cell are distinct). The code uses `np.roll`, so the edges wrap around and the board is a **discrete torus**:

```math
\mathbb T_{m,n}=\mathbb Z_m\times\mathbb Z_n .
```

A **configuration** is a function $`x:\mathbb T_{m,n}\to\lbrace 0,1\rbrace`$, that is, an $m\times n$ binary matrix. The set of all configurations is

```math
X_{m,n}=\lbrace 0,1\rbrace^{\mathbb T_{m,n}},\qquad |X_{m,n}|=2^{mn}.
```

### 2.2 Local and global maps

The number of live neighbours of cell $(i,j)$, with indices taken modulo $m$ and $n$, is

```math
N_x(i,j)=\sum_{a,b\in\lbrace-1,0,1\rbrace,\ (a,b)\ne(0,0)}x(i+a,\ j+b).
```

The **local rule** $f:\lbrace0,1\rbrace\times\lbrace0,\dots,8\rbrace\to\lbrace0,1\rbrace$ is

```math
f(s,N)=\begin{cases}1&\text{if }N=3,\\ 1&\text{if }s=1\text{ and }N=2,\\ 0&\text{otherwise.}\end{cases}
```

The **global map** (one generation) applies $f$ to every cell simultaneously:

```math
\Phi:X_{m,n}\to X_{m,n},\qquad \Phi(x)(c)=f\big(x(c), N_x(c)\big).
```

The game is the sequence $`x,\ \Phi(x),\ \Phi^2(x),\dots`$, called the **orbit** of $x$. So the program is a **discrete-time dynamical system** $`(X_{m,n},\Phi)`$.

### 2.3 Dictionary: code and mathematics

| Code | Mathematics |
|---|---|
| `board` | configuration $`x\in X_{m,n}`$ |
| `np.roll(board, d, axis)` | shift operator on the torus |
| `count_neighbors` | $`N_x`$, a circular convolution (Section 3) |
| `next_generation` | global map $\Phi$ |
| `survives \| born` | $`\Phi(x)=\mathbf 1[N_x=3]+x\cdot\mathbf 1[N_x=2]`$ |
| `random_board` | sample from a Bernoulli product measure with $\rho=0.25$ |
| `compute_layout` | board size from window size (Section 12) |
| `elapsed_ms`, `interval` | fixed-step time accumulator (Section 12) |

---

## 3. Counting neighbours: shifts, convolution and Fourier

### 3.1 Shifts

Let $`S_y`$ and $`S_x`$ shift a configuration cyclically by one row and one column. `np.roll(board, 1, axis=0)` is $`S_y`$, and `np.roll(board, -1, axis=1)` is $`S_x^{-1}`$. On a torus,

```math
S_y^{m}=S_x^{n}=I .
```

Adding the 8 non-trivial shifts gives the neighbour count:

```math
N_x=\Big(\sum_{a,b\in\lbrace-1,0,1\rbrace}S_y^{a}S_x^{b}-I\Big)x .
```

### 3.2 Separability: a faster count

The sum over all 9 offsets factorizes:

```math
\sum_{a,b}S_y^{a}S_x^{b}=\big(S_y^{-1}+I+S_y\big)\big(S_x^{-1}+I+S_x\big).
```

So the $3\times3$ box sum needs only **4 calls to `np.roll`** instead of 16 (two for each of the 8 neighbours). The result is identical, and this is how the program counts:

```python
def count_neighbors(board):
    columns = board + np.roll(board, 1, axis=0) + np.roll(board, -1, axis=0)
    blocks = columns + np.roll(columns, 1, axis=1) + np.roll(columns, -1, axis=1)
    return blocks - board  # A cell is not its own neighbor.
```

### 3.3 Fourier diagonalization

Equivalently, $`N_x=K*x-x`$, where $K$ is the $3\times3$ all-ones kernel and $`*`$ is **circular convolution**. The 2D discrete Fourier transform diagonalizes it. Each character $e^{2\pi i(ky/m+lx/n)}$ is an eigenvector of the neighbour-count operator with eigenvalue

```math
\lambda_{k,l}=\big(1+2\cos\tfrac{2\pi k}{m}\big)\big(1+2\cos\tfrac{2\pi l}{n}\big)-1,\qquad k\in\mathbb Z_m,\ l\in\mathbb Z_n .
```

Consequences:

* The spectrum lies in $[-4,8]$. The value $-4$ is attained when $m$ or $n$ is even.
* The largest eigenvalue is $`\lambda_{0,0}=8`$, with a constant eigenvector.
* Summing over the board gives a counting identity: every live cell is counted as a neighbour exactly 8 times.

```math
\sum_c N_x(c)=8\sum_c x(c).
```

---

## 4. The rule as algebra

"Born" and "survives" can never both be true for the same cell, so the rule is a sum of two indicator functions:

```math
\Phi(x)=\mathbf 1[N_x=3]+x\cdot\mathbf 1[N_x=2].
```

Another form uses the total $`T=N_x+x`$ over the full $3\times3$ block:

```math
\Phi(x)=1\iff T=3\ \ \text{or}\ \ (T=4\text{ and }x=1).
```

The rule depends on the neighbours only through their **sum**, which makes it **outer-totalistic**. It is therefore invariant under rotations and reflections of the neighbourhood.

---

## 5. Determinism

**Theorem 1.** If $`x_0=y_0`$ on boards of the same size, then $`\Phi^t(x_0)=\Phi^t(y_0)`$ for every $t\ge0$.

*Proof.* Induction on $t$. The case $t=0$ is the hypothesis. If $`\Phi^t(x_0)=\Phi^t(y_0)`$, applying the function $\Phi$ to both sides gives the case $t+1$. $\square$

**What this means for the program**

* The only random element is the `R` key (`random_board`). The evolution itself is fully deterministic.
* **The board size is part of the initial condition.** The torus depends on the window size, and `resize_board` crops or pads the matrix. The same drawing on two board sizes is **two different dynamical systems**.
* Determinism holds **forward only**. Different configurations can lead to the same successor (Section 7).

To see the effect of board size, start the R-pentomino (Section 13) on an $s\times s$ torus and count live cells at generation 2499:

| Torus size | Live cells |
|---|---|
| 40 × 40 | 57 |
| 60 × 60 | 129 |
| 100 × 100 | 145 |
| 200 × 200 | 155 |

The pattern is identical but the fate is not, because gliders and debris wrap around and collide with the rest.

---

## 6. Every game ends in a cycle

**Theorem 2 (eventual periodicity).** For every orbit $`x_{t+1}=\Phi(x_t)`$ there are a **pre-period** $\tau\ge0$ and a **period** $p\ge1$ with $`x_{t+p}=x_t`$ for all $t\ge\tau$, and $\tau+p\le2^{mn}$.

*Proof.* The $2^{mn}+1$ configurations $`x_0,\dots,x_{2^{mn}}`$ lie in a set of size $2^{mn}$, so by the pigeonhole principle $`x_a=x_b`$ for some $a<b$. By Theorem 1 the orbit repeats from $a$ on with period dividing $b-a$. $\square$

In graph terms, $\Phi$ defines a **functional graph** on $`X_{m,n}`$: every node has exactly one outgoing edge. Each connected component is a single cycle (an **attractor**) with trees of transient states feeding into it. Period 1 is a still life (possibly the empty board). Longer periods are oscillators or patterns travelling around the torus (Section 9).

### 6.1 How large is the state space?

A $1920\times1080$ window with `CELL_SIZE = 12` gives a $90\times160$ board with $14{,}400$ cells:

```math
|X|=2^{14400}\approx10^{4335}.
```

The bound $\tau+p\le2^{14400}$ is useless in practice, so behaviour on large boards has to be explored experimentally.

### 6.2 Exact computation on tiny tori

For small boards the whole functional graph can be built by brute force ([Section 14.2](#142-exact-functional-graph-of-a-small-torus)).

| Torus | States | States with no predecessor | Cyclic states | Attractors | Longest transient |
|---|---|---|---|---|---|
| 4 × 4 | 65,536 | 47,657 (72.7%) | 1,245 | 345 | 9 steps |
| 4 × 5 | 1,048,576 | 769,411 (73.4%) | 1,097 | 461 | 21 steps |
| 5 × 5 | 33,554,432 | 25,033,436 (74.6%) | 8,406 | 5,181 | 51 steps |

Number of distinct cycles of each period:

| Torus | period: number of cycles |
|---|---|
| 4 × 4 | 1: 53, 2: 180, 4: 16, 8: 96 |
| 4 × 5 | 1: 313, 2: 32, 4: 20, 5: 8, 6: 60, 8: 20, 10: 8 |
| 5 × 5 | 1: 3456, 2: 1225, 3: 200, 4: 200, 5: 20, 10: 60, 20: 20 |

Almost all states are transient, roughly three quarters cannot be reached from any state, and the longest transient grows quickly with board size.

---

## 7. Irreversibility and Gardens of Eden

### 7.1 The map is not injective

An isolated cell has no neighbours and dies, so

```math
\Phi(\text{single cell})=\Phi(\text{empty})=\text{empty}.
```

Therefore $\Phi$ is **not invertible**: information is destroyed and the game has an arrow of time.

### 7.2 Gardens of Eden

A configuration with **no predecessor**, $x\notin\Phi(X)$, is called a **Garden of Eden**. It can exist only as a starting position.

**Finite board.** $`X_{m,n}`$ is finite and $\Phi$ is not injective, so $\Phi$ is not surjective: Gardens of Eden exist. On the small tori above they are about 73–75% of all states.

**Infinite plane.** The **Moore–Myhill theorem** says that a cellular automaton on $\mathbb Z^2$ is surjective if and only if it is **pre-injective**: two configurations that differ in finitely many cells and have the same image must be equal. The empty board and the single cell differ in one cell and have the same image. So $\Phi$ is not pre-injective, hence not surjective, and Gardens of Eden exist on the infinite plane too.

So running the game backwards can be ambiguous (several predecessors) or impossible (none). For general two-dimensional cellular automata, even deciding whether a rule is surjective is undecidable (Kari, 1994).

---

## 8. Sensitivity: what happens if one cell changes?

### 8.1 Nothing travels faster than one cell per generation

Let $`d_\infty`$ be the **Chebyshev distance** $\max(|\Delta i|,|\Delta j|)$, measured with wrap-around, and let $`B_t(D)`$ be the set of cells within distance $t$ of a set $D$.

**Theorem 3 (light cone).** If $x$ and $y$ differ only on $D$, then $\Phi^t(x)$ and $\Phi^t(y)$ differ only inside $`B_t(D)`$.

*Proof.* $\Phi(x)(c)$ depends only on the $3\times3$ block around $c$. If that block does not meet $D$, then $\Phi(x)(c)=\Phi(y)(c)$. This gives $t=1$; induction gives all $t$. $\square$

So the "speed of light" is 1 cell per generation. After one flipped cell, at most $(2t+1)^2$ cells can differ after $t$ generations.

### 8.2 The topological view

On the infinite plane, define

```math
d(x,y)=2^{-\min\lbrace \lVert c\rVert_\infty :\ x(c)\ne y(c)\rbrace}\quad(x\ne y),\qquad d(x,x)=0.
```

Two configurations are close when they agree on a large square around the origin. The **Curtis–Hedlund–Lyndon theorem** says that a map is the global map of a cellular automaton **if and only if** it is continuous and commutes with all translations.

Continuity is not stability: it only controls a **bounded region over a bounded time**.

### 8.3 No superposition

Some cellular automata are **linear over $`\mathbb F_2`$** (for example "XOR of the neighbours"). For them $\Phi(x\oplus y)=\Phi(x)\oplus\Phi(y)$, so the effect of a change can be computed separately. Life is **not** linear:

```
x          y          x xor y    Φ(x xor y)   Φ(x) xor Φ(y)
.....      .....      .....      .....        .....
.....      .O...      .O...      .....        .....
...O.      .....      ...O.      ..O..        .....
...O.      .....      ...O.      .....        .....
.....      .....      .....      .....        .....
```

Both $x$ and $y$ die completely in one step. But their union has a dead cell with exactly 3 neighbours, which is **born**. The effect of a change depends on its context.

### 8.4 Measured sensitivity on random soups

**Experiment:** 300 random soups of density $0.25$ on a $100\times100$ torus. Flip one random cell in each and compare with the unperturbed run using the **Hamming distance** $`H_t`$, the number of cells that differ.

| Generation | Runs that coincide again | Median $`H_t`$ | Mean $`H_t`$ |
|---|---|---|---|
| 0 | 0% | 1 | 1.0 |
| 1 | 2.3% | 4 | 4.3 |
| 5 | 3.3% | 25 | 24.0 |
| 10 | 3.3% | 63 | 62.1 |
| 25 | 3.3% | 208.5 | 204.2 |
| 50 | 3.3% | 453 | 448.9 |
| 100 | 3.3% | 971 | 938.0 |
| 200 | 3.3% | 1271 | 1232.4 |
| 400 | 3.3% | 1079.5 | 1050.4 |
| 600 | 3.3% | 953 | 930.3 |

* **Healing is rare but permanent.** In 10 of 300 runs the change vanished within 3 generations. (For example, a block with one cell removed is an L-shape, and the missing corner is born again.) By Theorem 1 the two runs then stay equal forever.
* **Otherwise the damage spreads**, well inside the bound: at $t=10$ the median is 63 and the bound is 441.
* **It then saturates** near the value for two independent soups. With density $q\approx0.05$ these differ in about $2q(1-q) mn\approx950$ cells.

In short, for typical dense starts one flipped cell eventually yields a history that looks unrelated to the original.

---

## 9. Symmetries, spaceships and the torus

### 9.1 Symmetries commute with the dynamics

Let $g$ be a symmetry of the board: any translation, reflection or $180^\circ$ rotation, and on square boards also the $90^\circ$ rotations. Because all neighbours are treated identically,

```math
\Phi(g\cdot x)=g\cdot\Phi(x).
```

**Corollary.** If $g\cdot x=x$, then $g\cdot\Phi^t(x)=\Phi^t(x)$ for all $t$. A symmetric start stays symmetric forever, however chaotic it looks. To break a symmetry you must change the start asymmetrically.

### 9.2 Still lifes, oscillators and spaceships

Let $`\tau_v`$ be translation by a vector $v$.

* A **still life** satisfies $\Phi(x)=x$.
* An **oscillator of period $p$** satisfies $\Phi^p(x)=x$, with $p\ge2$ minimal.
* A **spaceship** satisfies $`\Phi^p(x)=\tau_v x`$ with $v\ne0$. Its speed is $`\lVert v\rVert_\infty/p`$.

The **glider** has $p=4$, $v=(1,1)$: speed $c/4$ diagonally, where $c=1$ is the speed of light. The **lightweight spaceship** has $p=4$ and moves 2 cells along a row: speed $c/2$, the maximum possible for orthogonal spaceships.

### 9.3 Spaceships come back

On a torus the glider wraps around. It shifts by $(1,1)$ every 4 generations, so it returns when $t/4$ is a multiple of both $m$ and $n$:

```math
T_{\text{glider}}=4\cdot\mathrm{lcm}(m,n)\qquad(m,n\ge5).
```

For example, a $20\times30$ board gives 240 generations and a $7\times9$ board gives 252. On boards with a side shorter than 5 the glider touches itself and the formula fails.

---

## 10. Random starts: density dynamics

### 10.1 What `random_board` samples

Each cell is independently alive with probability $\rho=0.25$, so the initial population is $`P_0\sim\mathrm{Binomial}(mn,\rho)`$:

```math
\mathbb E[P_0]=\rho mn,\qquad \mathrm{Var}[P_0]=mn \rho(1-\rho).
```

On the $90\times160$ board the mean is $3{,}600$ with standard deviation about $52$, a relative fluctuation of 1.4%.

### 10.2 The first generation is exact

If cells are independent with density $p$, then $`N_x\sim\mathrm{Binomial}(8,p)`$, independent of the cell itself. The density after one generation is

```math
F(p)=\binom83p^3(1-p)^5+p\binom82p^2(1-p)^6=28p^{3}(1-p)^{5}(3-p).
```

So $F(0.25)=0.2855$. A $2000\times2000$ simulation went from $0.2501$ to $0.2858$.

### 10.3 The mean-field map and why it fails

If independence persisted, the density would follow $`p_{t+1}=F(p_t)`$, with these fixed points:

| Fixed point | Slope $F'(p)$ | Stability |
|---|---|---|
| $0$ | $0$ | stable (extinction) |
| $\approx0.1925$ | $\approx1.74$ | unstable (threshold) |
| $\approx0.3702$ | $\approx-0.079$ | stable |

Starting at $0.25$, the iteration gives $`0.2855,\ 0.3294,\ 0.3624,\ 0.3704,\dots\to0.3702`$. It predicts that the board *fills up* to about 37%.

A $400\times400$ simulation does the opposite:

| Generation | 0 | 1 | 2 | 5 | 10 | 50 | 100 | 299 |
|---|---|---|---|---|---|---|---|---|
| Density | 0.2503 | 0.284 | 0.2467 | 0.2337 | 0.2029 | 0.118 | 0.091 | 0.063 |

After the first step, neighbouring cells are **correlated**, so the independence assumption breaks and the prediction is wrong even qualitatively.

---

## 11. Computability and complexity

* **Universality.** Life is **Turing-complete**: gliders serve as signals from which logic circuits and a universal Turing machine can be built (Berlekamp, Conway and Guy; Rendell).
* **Undecidability on the infinite plane.** No algorithm can decide, for every finite starting pattern, whether it will die out or whether a given cell will ever become alive.
* **Decidability on a torus.** The state space is finite, so simulating until a repeat settles any such question, although the orbit can be impractically long.
* **Cost per generation.** $\Theta(mn)$. The separable count of Section 3.2 uses a quarter of the rolls but has the same order.
* **Hashlife.** Gosper's algorithm uses quadtrees and memoization to jump exponentially far ahead on regular patterns.

---

## 12. Other maths in the code

**Layout.** For a window of $W\times H$ pixels there are $n=\lfloor W/12\rfloor$ columns and $m=\lfloor H/12\rfloor$ rows. The board is centred with offsets $`o_x=\lfloor(W-12n)/2\rfloor`$ and $`o_y=\lfloor(H-12m)/2\rfloor`$, each at most 5 pixels.

**Mouse to cell.** A click at pixel $(x,y)$ maps to column $`\lfloor(x-o_x)/12\rfloor`$ and row $`\lfloor(y-o_y)/12\rfloor`$. Toggling is $s\mapsto1-s$, which is its own inverse. A drag gives the new value of its first cell to every cell on the line between consecutive mouse positions, so fast movements leave no gaps.

**Resizing.** `resize_board` copies the overlapping block and pads the rest with dead cells. The result lives on a different torus (Section 5).

**Time stepping.** At the initial speed (`SPEED = 10`) the interval is $\Delta=100$ ms. An accumulator $e$ gains the frame time, the loop runs $g=\lfloor e/\Delta\rfloor$ generations and keeps $e-g\Delta$. The average is 10 generations per second at any frame rate, as long as computation keeps up. Each frame adds at most `MAX_FRAME_MS = 250` ms, so a long freeze does not cause a burst, and neither does resuming, because pausing resets `elapsed_ms`.

**Drawing.** `surfarray` indexes `[x, y]` while the board is `[row, column]`, hence `board.T`. A one-pixel-per-cell image is scaled by `CELL_SIZE` in a single `pygame.transform.scale` call.

---

## 13. Pattern catalogue

`O` is alive and `.` is dead.

### 13.1 Still lifes (period 1)

```
Block (4)    Beehive (6)    Loaf (7)    Boat (5)
OO           .OO.           .OO.        OO.
OO           O..O           O..O        O.O
             .OO.           .O.O        .O.
                            ..O.
```

### 13.2 Oscillators

```
Blinker (3, period 2)    Toad (6, period 2)    Beacon (8, period 2)
OOO                      .OOO                  OO..
                         OOO.                  OO..
                                               ..OO
                                               ..OO
```

**Pulsar** (48 cells, period 3, with the full symmetry of the square):

```
..OOO...OOO..
.............
O....O.O....O
O....O.O....O
O....O.O....O
..OOO...OOO..
.............
..OOO...OOO..
O....O.O....O
O....O.O....O
O....O.O....O
.............
..OOO...OOO..
```

**Pentadecathlon** (period 15). A row of 10 cells settles into it:

```
OOOOOOOOOO
```

### 13.3 Spaceships

```
Glider (period 4, speed c/4,      Lightweight spaceship (period 4,
moves down-right)                 speed c/2, moves left)
.O.                               .O..O
..O                               O....
OOO                               O...O
                                  OOOO.
```

### 13.4 Methuselahs

Small patterns with long histories. These figures are for the **unbounded plane**; on a torus they differ once debris wraps around.

| Pattern | Initial cells | Fate | Maximum population |
|---|---|---|---|
| R-pentomino | 5 | stable at generation 1103, 116 cells (including 6 gliders) | 319 |
| Diehard | 8 | disappears at generation 130 | 40 |
| Acorn | 7 | stable at generation 5206, 633 cells | 1057 |

```
R-pentomino    Diehard     Acorn
.OO            ......O.    .O.....
OO.            OO......    ...O...
.O.            .O...OOO    OO..OOO
```

### 13.5 Gun

The **Gosper glider gun** (36 cells, period 30) emits a glider every 30 generations, so on the plane the population grows without bound, by 5 cells per period. It was the first known finite pattern with unbounded growth (1970).

```
........................O...........
......................O.O...........
............OO......OO............OO
...........O...O....OO............OO
OO........O.....O...OO..............
OO........O...O.OO....O.O...........
..........O.....O.......O...........
...........O...O....................
............OO......................
```

On a torus the gliders eventually come around and hit the gun.

### 13.6 Placing patterns in the program

Keys `1` to `5` place these patterns while paused, with the top-left corner at the cursor. `stamp` writes the cells, wrapping around the edges:

```python
PATTERNS = {
    "glider":  [".O.", "..O", "OOO"],
    "lwss":    [".O..O", "O....", "O...O", "OOOO."],
    "rpent":   [".OO", "OO.", ".O."],
    "acorn":   [".O.....", "...O...", "OO..OOO"],
    "diehard": ["......O.", "OO......", ".O...OOO"],
}

def stamp(board, pattern, row, col):
    """Write a pattern with its top-left corner at (row, col), wrapping around the edges."""
    rows, cols = board.shape
    for i, line in enumerate(pattern):
        for j, char in enumerate(line):
            if char == "O":
                board[(row + i) % rows, (col + j) % cols] = 1
```

To add a pattern, add an entry to `PATTERNS`. The keys follow the order of the dictionary, up to `9`.

---

## 14. Reproducing the experiments

The snippets need only NumPy (Python 3.9 or later).

### 14.0 Reference step function

```python
import numpy as np

def next_generation(board):
    rows = board + np.roll(board, 1, 0) + np.roll(board, -1, 0)
    n = rows + np.roll(rows, 1, 1) + np.roll(rows, -1, 1) - board
    return ((n == 3) | ((n == 2) & (board == 1))).astype(board.dtype)
```

### 14.1 Perturbation experiment (Section 8.4)

```python
import numpy as np
rng = np.random.default_rng(11)

def step(B):                                   # B has shape (trials, m, n)
    nb = np.zeros_like(B)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx:
                nb += np.roll(np.roll(B, dy, 1), dx, 2)
    return ((nb == 3) | ((nb == 2) & (B == 1))).astype(np.int8)

T, m, n = 300, 100, 100
x = (rng.random((T, m, n)) < 0.25).astype(np.int8)
y = x.copy()
y[np.arange(T), rng.integers(0, m, T), rng.integers(0, n, T)] ^= 1   # flip one cell per trial

for t in range(601):
    if t in (0, 1, 5, 10, 25, 50, 100, 200, 400, 600):
        d = (x != y).sum((1, 2))               # Hamming distance per trial
        print(t, f"healed {np.mean(d == 0)*100:.1f}%  median {np.median(d)}  mean {d.mean():.1f}")
    x, y = step(x), step(y)
```

### 14.2 Exact functional graph of a small torus

```python
import numpy as np
from collections import Counter

def analyze(m, n):
    N = m * n; S = 1 << N
    succ = np.empty(S, dtype=np.int64)
    weights = 1 << np.arange(N, dtype=np.int64)
    CH = 1 << min(N, 20)
    for st in range(0, S, CH):
        ids = np.arange(st, min(S, st + CH), dtype=np.int64)
        B = ((ids[:, None] >> np.arange(N)) & 1).astype(np.int8).reshape(-1, m, n)
        nb = np.zeros_like(B)
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                if dy or dx:
                    nb += np.roll(np.roll(B, dy, 1), dx, 2)
        nxt = ((nb == 3) | ((nb == 2) & (B == 1))).astype(np.int64)
        succ[ids] = (nxt.reshape(-1, N) * weights).sum(1)

    indeg = np.bincount(succ, minlength=S)
    gardens_of_eden = int((indeg == 0).sum())

    # peel away transient states layer by layer; what remains lies on cycles
    alive = np.ones(S, bool); deg = indeg.copy(); rounds = 0
    frontier = np.where(deg == 0)[0]
    while len(frontier):
        alive[frontier] = False; rounds += 1
        targets, counts = np.unique(succ[frontier], return_counts=True)
        deg[targets] -= counts
        frontier = targets[(deg[targets] == 0) & alive[targets]]

    seen = np.zeros(S, bool); cycles = Counter()
    for s in np.where(alive)[0]:
        if seen[s]:
            continue
        L, x = 0, s
        while not seen[x]:
            seen[x] = True; x = succ[x]; L += 1
        cycles[L] += 1
    return gardens_of_eden, rounds, dict(sorted(cycles.items()))

print(analyze(4, 4))   # (47657, 9, {1: 53, 2: 180, 4: 16, 8: 96})
```

The 5 × 5 case needs roughly 1 GB of memory.

### 14.3 Glider period on a torus (Section 9.3)

Uses `next_generation` from 14.0.

```python
import math

m, n = 20, 30
start = np.zeros((m, n), int)
start[1:4, 1:4] = [[0, 1, 0], [0, 0, 1], [1, 1, 1]]

x = start.copy()
for t in range(1, 4 * math.lcm(m, n) + 1):
    x = next_generation(x)
    if np.array_equal(x, start):
        print("returns after", t, "generations")     # 240 = 4 * lcm(20, 30)
        break
```

---

## 15. References

* M. Gardner, "The fantastic combinations of John Conway's new solitaire game 'life'", *Scientific American*, 1970.
* E. F. Moore, "Machine models of self-reproduction", 1962; J. Myhill, "The converse of Moore's Garden-of-Eden theorem", 1963.
* G. A. Hedlund, "Endomorphisms and automorphisms of the shift dynamical system", 1969.
* E. Berlekamp, J. Conway and R. Guy, *Winning Ways for Your Mathematical Plays*, 1982.
* R. W. Gosper, "Exploiting regularities in large cellular spaces", *Physica D*, 1984.
* J. Kari, "Reversibility and surjectivity problems of cellular automata", *Journal of Computer and System Sciences*, 1994.
* P. Rendell, *Turing Machine Universality of the Game of Life*, Springer, 2016.
