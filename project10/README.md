# Introduction
In this project, we implement the Baum Welch algorithim. In the previous modules (Viterbi, and Forward/Backward/Forward-Backward) we were given the initial, transition, and emission probabilities for the hidden states; hwoever for Baum-Welch we have to determine those through Machine Learning in the algorithm. We are given unlabelled observations, and the model must learn its own parameters.

This type of algorithm is more applicable in bioinformatic and genomic work. When starting a sequencing project, you don't know what each state is, or the likelihood of being in each state. You want the algorithm to be able to learn this based off the observations you are given, rather than having to rely on hard coded transistion, emmission, and initial probabilities.

Baum Welch is an example of an EM algorithm:
- **E-step (Expectation):** with current parameters, compute how much each hidden state and each transition weight for explaining the model (Forward-Backward from Project 9)
- **M-Step (Maximization):** treat expected counts as real counts, and re-estimate each probability for each hidden state

## Steps of Baum Welch (1 iteration):
0. populate positions with initially vague and random guess (`numpy.random.dirichlet()`)
1. turn the guess into a soft path (`forward_backwards()`)
2. split emission weight among different states at that position 
3. split transition probability of current observation to next observation between states
4. add the pieces to get expected counts
5. divide expected counts by row totals to update the model
6. updated model explains observations better

*repeat steps 1-6 until model converges*

## Considerations:
**Convergence:** Our model will update `log(P(x))` to find the highest likelihood of the hidden states. It will only ever increase (never decrease) or stop increasing. We set a parameter to say when our model has stopped increasing enough that we can call it most optimal.
**Probabilities of 0:** The model is trained on different data than it is run on, so there is a chance that some emission or transition probabilities will not be seen in the training data. If that is the case, the model will deem this state/transition as impossible, setting the probability to `0`, which is unrecoverable. To avoid this, we add pseudocounts to probabiltis that are not seen.
**Local optima:** Baum-Welch is guarnateed to keep improving, but may find a local optima. This counld happen if it was "climbing the hill" of a smal peak. Since the model can not go down in `log(P(x))`, it would reach the top of that small peak and declare an optimum. It can not account for any taller peaks (global optima) that may lie elsewhere.

# Pseudocode

```
def INITIALIZE(seqs, states, pseudocount):
    num_states  = number of states
    symbols     = sorted unique characters across all seqs
    num_symbols = number of symbols

    def IMPUTE(rows, cols):
        draw each row from Dirichlet(alpha = 1)      # uniform over all distributions
        add pseudocount to every entry               # no zeros
        renormalize each row to sum to 1
        if any row sum is not ~1: raise error
        return matrix

    init  = Dirichlet(alpha = 1) over states, + pseudocount, renormalized
    trans = random_rows(num_states, num_states)
    emit  = random_rows(num_states, num_symbols)

    convert init, trans, emit into dictionaries keyed by state / symbol
    set model parameters to these dictionaries


def EXPECTATION(seqs):                                   # E-step
    init_counts  = 0 for each state
    trans_counts = 0 for each (state k, state l)
    emit_counts  = 0 for each (state, symbol)
    total_log_px = 0

    FOR each seq in seqs:
        fwd,  log_px = forward(seq)
        bwd,  log_px = backward(seq)
        gamma        = forward_backward(seq)         # gamma[i][k] = P(state k at i | seq)
        total_log_px += log_px

        FOR each state k:
            init_counts[k] += gamma[0][k]            # expected starting state

        FOR each position i, symbol = seq[i]:
            FOR each state k:
                emit_counts[k][symbol] += gamma[i][k]

        FOR i = 0 to len(seq) - 2:
            FOR each state k, each state l:
                log_xi = fwd[i][k] + log_trans[k][l]
                         + log_emit[l][seq[i+1]] + bwd[i+1][l] - log_px
                trans_counts[k][l] += exp(log_xi)    # P(k at i, l at i+1 | seq)

    return init_counts, trans_counts, emit_counts, total_log_px


def MAXIMIZATION(init_counts, trans_counts, emit_counts, pseudocount):   # M-step
    def NORMALIZE(counts):
        add pseudocount to each count
        divide each by the total
        return normalized dictionary

    new_init  = normalize(init_counts)
    new_trans = normalize(each row of trans_counts)
    new_emit  = normalize(each row of emit_counts)
    set model parameters to new_init, new_trans, new_emit


def ITERATE_UNTIL_CONVERGED(seqs, max_iter, tolerance, pseudocount):
    previous_log_px = -infinity
    iteration = 0

    WHILE iteration < max_iter:
        counts..., log_px = EXPECTATION(seqs)
        improvement = log_px - previous_log_px

        every print_every iterations: print iteration, log_px, improvement

        IF improvement < tolerance:
            print "converged"
            return log_px

        MAXIMIZATION(counts..., pseudocount)
        previous_log_px = log_px
        iteration += 1

    print "stopped at max_iter"
    return log_px
```

# Tests and Example Output
**Toy Dataset:**
```
obs = ["GGCACTGAA", "ATGCAATGC", "AATGCCTGA"]
hmm = HiddenMarkovModel()
hmm.baum_welch(seqs=obs, states=["S1", "S2", "S3"])
```
**Output (varies with each run)**
```
number of symbols: 4
init_probs: {'S1': 0.9295238776660877, 'S2': 0.002922473993066958, 'S3': 0.06755364834084525}
init_probs sum: 0.9999999999999999
trans_probs:
 {'S1': {'S1': 0.16320386686736266, 'S2': 0.13245259050959077, 'S3': 0.7043435426230465}, 'S2': {'S1': 0.04335820708774253, 'S2': 0.2952431212289993, 'S3': 0.6613986716832582}, 'S3': {'S1': 0.47341738724759413, 'S2': 0.4139131407888012, 'S3': 0.11266947196360468}}
trans_probs sum: [1. 1. 1.]
emit_probs:
 {'S1': {'A': 0.07634014140382411, 'C': 0.16819811920588798, 'G': 0.5082604074743922, 'T': 0.24720133191589563}, 'S2': {'A': 0.2524341459307184, 'C': 0.3871941561695012, 'G': 0.3017832105859119, 'T': 0.0585884873138684}, 'S3': {'A': 0.3948778053202283, 'C': 0.43265398139980277, 'G': 0.0182324742101168, 'T': 0.1542357390698521}}
emit_probs sum: [1. 1. 1.]
Iteration 0: log P(x) = -39.594824  (improvement inf)
Iteration 10: log P(x) = -29.752500  (improvement 0.411253)
Iteration 20: log P(x) = -27.448726  (improvement 0.41934)
Iteration 30: log P(x) = -23.039105  (improvement 0.000682451)
Converged after 34 iterations: log P(x) = -23.038850
Init probs: {'S1': 0.3334132396128542, 'S2': 0.6662532939243166, 'S3': 0.00033346646282912874}
Transition probs: {'S1': {'S1': 0.14296541139894006, 'S2': 0.8568917689942388, 'S3': 0.0001428196068211364}, 'S2': {'S1': 8.334409669765605e-05, 'S2': 0.5832331419570878, 'S3': 0.41668351394621456}, 'S3': {'S1': 0.9996000561243602, 'S2': 0.0001999353618629819, 'S3': 0.000200008513776789}}
Emission probs: {'S1': {'A': 0.00019659084732957598, 'C': 0.00021056540213480794, 'G': 0.9994500654360357, 'T': 0.00014277831449995544}, 'S2': {'A': 0.5998923184339994, 'C': 0.3999494047422371, 'G': 9.162068663024537e-05, 'T': 6.665613713329781e-05}, 'S3': {'A': 0.0002623654135143232, 'C': 0.00019991978781888923, 'G': 0.00020010735273972134, 'T': 0.9993376074459271}}
```

# Successes
Description of the team's learning points

# Struggles
**Implementation:** A main struggle we had was figuring out how to write this code. I think we had a general understanding of theoretically how this would work from the class lecture, but when we got to our first meeting we all seemed a little stuck on how to even begin. We spent a lot of time discussion and breaking down the individual steps we went over in lecture, and tried to make those into really small pieces to tackle one by one.
**numpy.dirichlet():** For initialization, we used the `numpy.random.dirichlet()` function to impute random numbers for our first guess. We all found this pretty confusing in the begining, and it took us some time to figure out the paramters for this function, and how to apply it to our code.
**Chromosome 22 data:**

# Personal Reflections
## Yulia
Group leader's reflection on the project

## Maggie
I found this project to be way more tedious than some of the other projects. It was hard for me to understand where to even begin with this project. I spent time tackling the initilization step, and I ran into issues pretty much everywhere, which I wasn't necessarily expecting. The `numpy.random.dirichlet()` function took me some time to understand and figure out how to implement for our algorithm. One of the biggest roadblocks I think we faced as a team this week was timing. We all seemed to have different schedules that did not line up for meetings, and I think we all could have benefitted from a litle more time polishing this project. 

## Justin
This project was definitely the hardest one so far. While I thought I understood the algorithm at a conceptual level from the lecture, I found it a lot harder to interpret into code than it usually is. I also found the lack of a sample run with results frustrating, because it made checking the code's functionality very difficult. Our group also struggled to find times to meet before Monday, making the time available for actual implementation short. We benefitted from using that meeting time to discuss the conceptual aspects of the algorithm that we didn't fully understand, bouncing questions off each other and thinking through it as a group.

# Generative AI Appendix
Claude AI was used to revise our pseudocode.