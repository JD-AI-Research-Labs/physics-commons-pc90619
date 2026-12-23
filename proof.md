# A loss certificate for the symmetric stochastic sandpile

**Theorem.** On $\mathbb Z$ take independent Poisson initial loads of mean $\mu$. At a rate-one clock ring at a site with at least two particles, two leave, each taking one independent fair nearest-neighbor step. Local fixation holds almost surely whenever

$$
 \mu < 1-\frac{1674182}{16777216}
     =0.90021097660064697265625.
$$

In particular the critical density is at least this number. The assertion at equality is left open.

We use the spatial upper-certificate construction of [Denis Titov, #5248](https://github.com/DTitovAI/physics-commons-research/blob/9230272da46efa15f92ee4f7d822b404c40d8f12/pc-90619-sandpile-fixation/proof.md) and the two-flux window of [Feng-Yuan Kuang, #5467](https://github.com/fykuang02/PC-90619/blob/d4720d5338929b1b7c696b1803d8239a9b9c8906/README.md), which gives 0.87799789013671875. The fair-parity approximation is also related to [#5247](https://github.com/DTitovAI/physics-commons-research/blob/8e1b9a7b079f72ca91e88c85dc8a75027201a2d7/pc-90608-sandpile-cutoff/proof.md). The main changes here are a moving cut on the unprocessed input, restarting the output at a successful free offer, a reduction to canonical strings and a dynamic calculation of the expected potential without listing the transition matrix. These permit eighteen positions. We give the construction and the finite calculation below.

## 1. Sufficient upper counts

Prepare independent infinite stacks of fair single directions at each site. A toppling uses the next pair of directions. Suppose we choose a finite even number $H_i\ge0$ of instructions at each site, with $H_0=0$. Write $L_i,R_i$ for the resulting left and right totals. It suffices to have positive probability of

$$
 s_i=\eta_i+R_{i-1}+L_{i+1}-H_i\le1
 \qquad\text{for all }i.
 \tag{1}
$$

There is no lower constraint on $s_i$. In any finite interval with killing on exit, a first legal toppling exceeding the counts would be at a site that has used all its instructions and received at most the indicated inflow. Its load is then at most one. This contradiction bounds all legal counts, including the origin's count by zero. The initial law is translation invariant and ergodic with finite density. Hence [Podder and Rolla, Lemmas 2.4 and 2.5](https://arxiv.org/pdf/2001.04268#page=7) imply almost sure fixation in the continuous-time model from positive probability that the limiting legal count at the origin is finite.

Require $\eta_0=0$ and $H_{-1}=H_0=H_1=0$. Work on the positive ray and use an independent reflected copy on the negative ray. For the edge from $i$ to $i+1$ put $F_i=R_i-L_{i+1}$, so $F_0=0$ and $s_i=\eta_i+F_{i-1}-F_i$.

At entry to site $i$ a history has chosen counts through site $i$ and satisfies (1) through $i-1$ on this ray. Its data are $R_i$ and $F_{i-1}$. Let $f$ be the lowest incoming flux retained and $a$ the greatest right total retained at that flux. For $W=17$ keep histories at $R_i=a-j$ for $0\le j\le W$. Mark position $j$ strong for flux $f$, weak for flux $f+1$, or empty, coded $2,1,0$ respectively. Keep the cheaper flux on a tie in position, with a fixed rule for remaining ties. Position zero is always strong.

At load $z=\eta_i$ an outgoing flux $g=f+z-1+d$ works for a strong position if $d\ge0$, and for a weak one if $d\ge1$. It requires an even prefix on stack $i+1$ with

$$
 L_{i+1}=\ell_*-x,\qquad
 \ell_*=a-f-z+1,\qquad x=j+d .
 \tag{2}
$$

The cost is $d$. We will only use $d=0,1,2$.

## 2. Columns and the ideal scan

### 2.1 Eligibility

The input string $b_0,\dots,b_W$ has $b_0=2$. Whenever a weak position is immediately followed by a strong one, delete the weak one. This is safe even as a simple discard. In fact every offer from it in (2) also comes from its successor at one lower cost and the same column. The canonical string omits the pair $12$.

For $x=0,\dots,W+1$ make a column digit $c_x$, using empty input outside the window.

* $c_x=2$ if $b_x=2$. Call this a free column, offering cost zero.
* Otherwise $c_x=1$ if $b_{x-1}>0$, offering cost one.
* Otherwise $c_x=0$.

A zero digit preceded by digit 1 offers cost two, flagged for use only in the tentative scan defined below. Allow a final zero at $W+2$ with this same rule. Indeed a preceding 1 at $x-1$ comes from a nonempty position $x-2$. All these offers are actual choices. There are no negative columns.

The column string starts with 2, ends at $W+1$ with 0 or 1, and omits the pair $20$. Conversely these conditions suffice. At $j=1,\ldots,W$, read a strong position when $c_j=2$ and otherwise a weak one exactly when $c_{j+1}=1$. This gives the inverse on canonical strings.

### 2.2 The fresh stack

Let $G_\ell$ be the number of rights after the $\ell$-th left and before the next left, starting at the beginning for $\ell=0$. These gaps are independent with mass $2^{-b-1}$ at $b\ge0$. Put $T(\ell)=\sum_{j<\ell}G_j$. All right counts from $T(\ell)$ to $T(\ell+1)$ inclusive are available at left count $\ell$, subject to evenness of the sum.

Start at $(\ell_*, T(\ell_*+1))$ and read backward. The horizontal coordinate $x$ is the drop in left count, the vertical coordinate the drop in right count. A visited point is eligible only at even parity of the sum of the actual counts. Every step flips parity. A vertical step undoes a right instruction and a horizontal step undoes a left. The successive runs of vertical steps before one horizontal step have lengths $G_{\ell_*}, G_{\ell_*-1},\dots$.

The **ideal scan** uses a fair initial parity independent of these fair steps. The finite rule uses no column beyond $W+2$. Section 4 controls the difference from a real fresh stack.

### 2.3 Choosing the first retained row

In a normal scan the first free offer has been found, the loss $q=0$, and we take its vertical coordinate as the new row zero. In a tentative scan the loss is provisionally $q=1$. At an even point, retain the best offer in the current output row. Cost $q$ is strong, cost $q+1$ weak. In the tentative scan any free offer immediately replaces the entire output so far by a strong row zero at that point and starts the normal scan there with $q=0$. Odd points make no offers. Evaluate the point before taking the next step.

Use the following start rule.

1. With fair even initial parity, the initial point starts a normal scan. With odd initial parity and a vertical first step, the next point starts a normal scan, still at column zero with all columns retained.
2. With odd parity and a horizontal first step we are at column 1 at even parity. If the original string has adjacent free columns, keep scanning without clipping until the first eligible free point. It exists almost surely. When entering the first column of such a pair at odd parity, the very next point is eligible and still in the pair. Ignore all earlier rows and start a normal scan at the free point.
3. In the remaining case no free pair exists, and column 1 has digit 1. Its cost-one offer starts a tentative scan with a strong row zero.

Only the first case uses column zero as an anchor. The first step in case 1 with odd parity happens before any clipping. Seeking a free column in case 2 uses whole geometric gaps, including the possibility of arbitrarily many vertical steps.

### 2.4 Moving cut

Once a normal or tentative scan starts, count output rows $y=0,\dots,W$ from its own starting point. At a vertical step entering row $y\ge1$, retain just the first

$$
 m=W+2-y
$$

column digits from the current column inclusive. Drop the rest. If the last retained digit is 2, keep its implied cost-one opportunity immediately after it. Equivalently, on advancing horizontally, shift the suffix by one digit and append 1 if its former last digit was 2, otherwise 0. A flagged zero in the current column remains flagged as long as it stays current. On moving horizontally a new current zero is flagged precisely if its predecessor was 1.

This clipping only discards choices. A free column $x$ really comes from a strong position $x$ and supplies both the implied cost-one offer at $x+1$ and, if needed, a cost-two offer at $x+2$. A surviving 1 similarly supplies the subsequent cost-two option. None of these operations moves the actual stack coordinate. A restart resets the row count and pads the surviving suffix with zeros, retaining its implied trailing 1 if present. It never restores discarded data. The active suffix can therefore be treated as ending in zeros once the last genuine or implied opportunities have been passed.

Stop on leaving row $W$ or when the suffix has no offers left. Canonicalize the output as above. With $y_*$ the **absolute** vertical drop at the final row zero, the next data are

$$
 f_{\rm new}=f+z-1+q,\qquad a_{\rm new}=T(\ell_*+1)-y_* .
$$

All occupied output positions have actual extensions of input histories. Row zero is strong throughout the resulting window. Relative to the new origin, the canonical output string is the only state needed for the next ideal transition.

## 3. Checking every state without constructing a transition matrix

Let $S=2^{24}$. The finite claim is that there exists an integer vector $v$ on all canonical inputs such that

$$
 \mathbb E_i[S q+v_{\rm next}]-v_i\le 1674182
 \quad\text{for every }i .
 \tag{3}
$$

The expectation uses the ideal scan. The proof is the finite integer computation in `window.hpp` and `verify.cpp`. We describe the recurrence to make the large calculation auditable. The functions `av` and `third` replace $(a+b)/2$ and $(a+2b)/3$ by their ceilings. All probabilities in the recursion are nonnegative, so replacing each mixture by its ceiling produces an upper bound.

### 3.1 Row recursion

The evaluation pays $v$ at a normal terminal state and $S+v$ at a tentative terminal state. First compute the normal scan values. In particular retain the array $R(C)$ for a free starting column of an available suffix $C$, at even parity with row zero strong. Later, any tentative reset to a free column uses $R$ at the surviving suffix.

At row $1\le y\le W$ the table index is the pair of the completed canonical prefix in positions $1,\ldots,y-1$ and the remaining $m=W+2-y$ columns. In a tentative scan the initial non-adjacency condition persists, and the leading zero can carry the extra flag. An intermediate table also records the current best digit $b=0,1,2$ and the parity of the point now visited.

For each prefix, suffix and digit $b$, let $E_b,O_b$ denote continuation values at even and odd parity. Write $H$ for the horizontal successor without a change of prefix. Write $D(b)$ for the vertical successor that appends $b$ canonically to the prefix, starts the next row with no offer yet, and drops the top column digit. At the final row $D(b)$ is the terminal value. The notation $E(D(b)),O(D(b))$ therefore uses the next row's digit-zero table or the same terminal value for both parities.

At a normal point the offer digit is the current column digit. At a tentative point a 1 offers a strong digit, a flagged zero a weak digit, and an unflagged zero no digit. Let $r$ be the maximum of $b$ and the offer digit. Apart from a tentative free point the updates are

$$
 E_b=\operatorname{av}\big(O_r(H),O(D(r))\big),\qquad
 O_b=\operatorname{av}\big(E_b(H),E(D(b))\big).
 \tag{4}
$$

At a tentative free point replace only $E_b$ by $R$ for the current column and its remaining suffix. The odd case makes no offer. An all-zero suffix with no flag finishes immediately, appending $b$ and filling the remaining output with zeros.

`row` applies (4) from $y=W$ down to 1. Within one row the shifted suffix is earlier in the order described below. Only the table for $b=0$ is needed by the previous row. The three arrays `P[b]` hold the other needed entries during evaluation of a single row.

### 3.2 Row zero and seeking a free offer

Row zero already has a strong offer. In `after`, the row-zero tables on suffixes with at most $W+1$ columns use (4) with the fixed best digit 2. Such suffixes are padded to length $W+1$ with final digit 0 or 1. Shifting them horizontally needs no extra trailing opportunity. The tentative table also stores the flagged case. For a full normal start with $W+2$ columns, `apply` forms $R$ by averaging the two odd-parity successors, dropping the first column on a horizontal step or the last one on a vertical step.

The unbounded preliminary search in case 2 of Section 2.3 needs just two values per suffix. On a free column with even parity use $R$. On a free column with odd parity average $R$ and the even search value at the next column. On any other column the number of vertical steps before advancing horizontally has even probability $2/3$, odd probability $1/3$. Thus the next column has opposite parity with probability $2/3$. `third` evaluates this mixture with the opposite parity weighted twice. The dummy value assigned to an entirely empty suffix in this preliminary search cannot be reached from a string with a free pair.

Let $B$ be the value after an initial odd parity and horizontal step. It is the even search value of case 2 or the tentative even continuation of case 3. Then the returned bound is

$$
 \operatorname{av}\big(R,\operatorname{av}(R,B)\big).
$$

All these structural recurrences follow from the independent steps of the ideal scan. In particular after seeking a free point the unrevealed steps still have the original law.

### 3.3 Indexing

`Lang` uses increasing base-four codes with the first digit least significant. Its three languages forbid $12$ for canonical prefixes, $20$ for general column strings, and both $20,22$ for columns without adjacent free digits. The integer `off[n][d]` counts ordinary words of length $n$ whose last digit is less than $d$. It is computed by summing the allowed preceding blocks, starting with one empty word. In calculating a rank the high zero digits can be implicit, since each has offset zero.

For each of the first two languages the count at length $n$ satisfies $a_n=3a_{n-1}-a_{n-2}$ with $a_0=1$, $a_1=3$. The omitted pair has distinct digits, so every length $n-2$ word accepts the first of these two digits. This leaves $a_{17}=14930352$ canonical input states with the fixed first digit omitted. The constructor checks the bijection with admissible column strings. The extra flag in a tentative scan inserts one copy right after each word with first digit zero. Its ordinal increment is the number of such earlier words, computed from the rank of the suffix with the first digit removed and whether the current first digit is nonzero.

Deleting the final suffix digit subtracts the starting offset of that block. Shifting the suffix horizontally strictly decreases its index except for the terminal empty suffix. Indeed its last nonzero digit moves to an earlier position, or its last digit 2 is replaced by 1. The flag disappears on leaving a flagged zero. `row` checks the decrease and the index after clipping. When appending a strong digit to the output, `append` merges the block ending in a weak digit with the one ending in an empty digit. Both have the same size $a_{n-1}$ for prefix length $n\ge1$. The later block ending in a strong digit also shifts down by $a_{n-1}$ because $12$ is forbidden.

### 3.4 The finite inequality

Start with $v^{(0)}_i=8S$ and let $U(v)$ denote the upper evaluation above. For 19 passes use

$$
 v^{(j+1)}_i=8S+U(v^{(j)})_i-U(v^{(j)})_{\rm singleton}.
$$

The singleton is the state with every digit after position zero empty. The twentieth pass evaluates the residual of $v=v^{(19)}$ directly. No convergence assumption is needed. The [recorded output](check_output.txt) gives

$$
 \max_i\big[U(v)_i-v_i\big]=1674182 .
$$

This proves (3). Every potential is checked to be in $[0,16S]$, so the bound arrays lie in $[0,17S]$. The largest averaging numerator is at most $51S+2<2^{32}$. The differences and recentering fit in signed 32 bits. The index tables use lengths through 19 with at most $102334155$ ordinary words. Packed digits use at most 38 bits. Products for array offsets are computed with `size_t` on a 64-bit platform. The program performs no floating-point arithmetic.

As a separate small test, `crosscheck.cpp` directly traverses the random paths with explicit columns and evaluates the same rounded expectations at width parameter 5 without the suffix tables. It checks all 144 canonical states at four potential vectors. The large certificate relies on the recurrence and its full computation.

## 4. Coupling to the physical stacks

For a fixed $K\ge1$, require $\ell_*-W-2\ge K$ for a physical step. Conditional on the past and the present load, the stack at $i+1$ is fresh. Conditional also on all gaps $G_K,\dots,G_{\ell_*}$, the remaining randomness in the starting parity comes from $T(K)$ modulo two. Since $\mathbb E[(-1)^{G_j}]=1/3$, its distance from a fair bit is $3^{-K}/2$.

The visited path uses only gaps in this conditioned range, including any unbounded preliminary search before a free pair. A sequence of independent geometric runs followed by horizontal steps is a sequence of fair step decisions up to the last needed column. Hence the joint law of the actual loss and next string is within $3^{-K}/2$ in total variation of the ideal rule. This argument handles the dependence of the initial parity on the observed part of the stack.

## 5. Infinite survival and fixation

Let $\lambda=1674182/S$ and $\mu<1-\lambda$. Center the potential by $V_i=v_i/S-8$, so $|V_i|\le8$. Before drawing the next load set $Y=f+V_i$, using $i$ here as the current state index. If the required stack depth fails, declare a virtual failure step with $q=1$, new flux $f+z$ and the singleton as new state. This is only an auxiliary stopped process.

For $Y\le-H$, one has $f\le-H+8$ and $\ell_*\ge H-7-z$. Thus a failure requires $z>H-W-K-9$. Conversely, on a virtual failure $f+z>a+1-W-2-K$, so $Y_{\rm new}>-H$ when $H>W+K+9$. The range of $q+V_{\rm new}$ has length at most 17. Conditioning on the fresh load, using (3) and the coupling just proved, and then averaging gives

$$
 \mathbb E[\Delta Y\mid\text{past}]
 \le \mu-1+\lambda+
 17\left(3^{-K}/2+
 \Pr\{\operatorname{Poisson}(\mu)>H-W-K-9\}\right).
$$

Choose $K$ and then $H$ large enough to make this strictly negative. Also $|\Delta Y|\le z+17$. The Poisson distribution has all exponential moments, so a Taylor expansion with uniformly bounded expected second-order remainder gives a fixed $\theta>0$ with $\mathbb E[e^{\theta\Delta Y}\mid\text{past}]\le1$ while $Y\le-H$. Stop $e^{\theta Y}$ on first exceeding $-H$. Starting at $Y_0<-H$ the probability of ever exceeding that level is at most $e^{\theta(Y_0+H)}<1$, by stopping first at a finite horizon and then letting it increase. On the complementary event there is no virtual failure.

To initialize, take an integer $A>H+8$ and prescribe that the first $A$ loads on the ray are empty. At site $i+1$ for $1\le i\le A$, starting with $R_1=0$, prescribe $R_i+i$ mixed pairs, one instruction in each direction per pair, and use that many pairs. Then $F_i=-i$ and $s_i=1$. These finitely many requirements have positive probability. Keep just the final singleton. The next load and the stack after it are fresh and $Y_0<-H$.

Survival therefore has positive probability. Each retained choice extends a choice from the previous step. The surviving tree is finitely branching with histories at every depth, so it admits an infinite path. Its counts satisfy (1) on the ray. The reflected construction and the empty origin supply (1) on all of $\mathbb Z$ with positive probability. Section 1 completes the proof.
