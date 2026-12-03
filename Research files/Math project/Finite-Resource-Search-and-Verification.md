# Can every quickly verifiable problem be solved quickly?

## A finite-resource formulation

Choose an input horizon, the largest instance we agree to process, and a budget we agree to call feasible. Ask which verification tasks can be solved on **every valid input** within both limits. Varying these numbers gives a family of precise questions. The finite statements use ordinary mathematics and explicit resource caps. One can use them without adopting a particular ultrafinitist logic.

### The definition

Fix a deterministic machine model, its instruction costs, and a binary encoding. An integer horizon H bounds the encoded input length. A verifier V accepts or rejects an input x and a proposed witness w. Fix a witness-length ceiling W(n) and a checking-time ceiling v(n), for every n up to H. Require V to halt within v(n) on every admissible pair, including rejected ones. A yes-instance has at least one accepted witness of length at most W(n).

The **search question** for V is whether there is one solver A with the following guarantees.

- The description of A, including its read-only tables and advice, fits in K bits. Its working memory fits in M(n) bits. Use a fixed machine with no uncharged custom hardware.
- On every valid input x of length n up to H, A outputs an accepted witness if one exists and returns NONE otherwise.
- A uses at most t(n) steps. The cost model specifies charges for input access, initialization, arithmetic precision, and output. A takes x as input. It receives no uncharged description tailored to x or its length.

The **decision question** replaces the output by YES or NO. The **universal question** asks whether the same solver resource ceilings suffice for every eligible verifier. In a fully finite comparison, also fix a verifier description limit and verifier memory budget before making that quantification. The solver may depend on the verifier. Requiring a procedure that *discovers* the solver within a specified budget is another explicit choice.

For a fixed verifier and memory and code caps, one can record the least worst-case search time over all admissible solvers at horizon H. Assign infinity if none is correct within the caps. The more informative object is often the set of attainable time and space budgets. The witnessing solver must meet all the advertised bounds simultaneously. Upper bounds come from algorithms. Lower bounds quantify over every admissible solver.

### Why a code budget matters

At a fixed H there are finitely many inputs. An unrestricted answer table can encode witnesses for the entire domain in advance. Its size, and the cost of accessing it, belong in the comparison.

There is a precise connection between finite horizons and uniform algorithms. Fix V, a single code cap K, and the same per-length bounds t, M and W at every horizon. Suppose that for every H there is a solver of at most K bits that succeeds through H. Then one solver succeeds at every length. There are finitely many program descriptions of at most K bits. If each one failed somewhere, choose one finite failing input per program. The longest chosen input would give a finite horizon at which every program fails. This is a classical statement about the whole family of finite questions. It gives no economical method for finding the surviving program or the first failing horizon.

The quantifiers matter. Classical P versus NP permits the solver and its polynomial bound to depend on the problem. The analogous finite question lets each eligible verifier have its own solver while fixing the resource ceilings for the proposed comparison. An explicitly larger budget can be allowed for solving than for checking.

### An exactly solvable example

Use a deterministic bit-query model. An input has N bits and is promised to be all zero or to contain at least h ones, where 1 ≤ h ≤ N. A witness is the index of a one. Checking a valid index takes one input query. The cost of reading or writing the index is separate.

The exact worst-case number of queries to decide the promise problem, or to find a witness and return NONE on an all-zero input, is N − h + 1. After at most N − h zero answers, h unread positions can still all be ones. Thus any algorithm following the all-zero transcript needs one more query. Conversely, scanning N − h + 1 distinct positions must find a one whenever the promise permits any. With a budget of q queries, the answer is therefore YES exactly when q ≥ N − h + 1.

For example, promising either zero or one-or-more marked positions among 1,000 requires 1,000 queries. Promising either zero or at least 990 reduces the requirement to 11. Checking a proposed position costs the same in both cases. These are exact information-access bounds in the stated model. They imply no unrestricted SAT lower bound. An exhaustive decision-tree calculation also reproduces the formula for all 36 pairs with N ≤ 8.

### The target for the SAT project

Start with explicit, canonically encoded CNFs with clauses of width at most three, at most n variables, and at most m clauses. Publish distinct budgets for finding a satisfying assignment or correctly reporting UNSAT, and for counting every assignment exactly. Verifying a given assignment can be done by inspecting at most three literal values per clause, plus the cost of decoding and accessing them in the chosen model.

There is a concrete transfer from decision to search. Decide the initial formula. On a YES answer, fix variables one at a time, asking whether the residual formula remains satisfiable with the next bit set to zero. Keep zero on YES and one on NO. The resulting assignment satisfies the original formula. This uses at most n + 1 decision calls, reuses the solver’s workspace between calls, and incurs explicit costs for making restrictions and writing the witness. Residual clauses may be short or empty, so the solver's supported domain must allow them or the cost of encoding them must be counted. A search algorithm also answers decision directly. Finite budgets expose the cost difference between these tasks.

Exact counting can answer decision by comparison with zero. A costly counting step gives no corresponding lower bound for deciding SAT or finding one assignment. For every proposed horizon and budget, benchmark outcomes, proved worst-case algorithm bounds, and lower bounds for all solvers answer different questions.

### Sources

- Stephen Cook gives the classical decision problem and explains why polynomial time is robust under changes among familiar machine models. [The P versus NP Problem](https://www.claymath.org/library/monographs/MPPc.pdf)
- Rohit Parikh asks what feasibility means for numbers and constructions that ordinary existence principles admit. [Existence and feasibility in arithmetic](https://www.cambridge.org/core/journals/journal-of-symbolic-logic/article/abs/existence-and-feasibility-in-arithmetic/1D2B8E92AC91241C8D0758C4D272894F)
- Virginia Vassilevska Williams surveys work distinguishing specific running times and the costs of reductions within and beyond P. [On some fine-grained questions in algorithms and complexity](https://people.csail.mit.edu/virgi/eccentri.pdf)
