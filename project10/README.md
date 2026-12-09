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
**Chr 22 Baum Welch Output**
```
number of symbols: 4
init_probs: {'S1': 0.13559961278292504, 'S2': 0.8644003872170749}
init_probs sum: 1.0
trans_probs:
 {'S1': {'S1': 0.5903707381430281, 'S2': 0.40962926185697207}, 'S2': {'S1': 0.5000420396895816, 'S2': 0.49995796031041845}}
trans_probs sum: [1. 1.]
emit_probs:
 {'S1': {'A': 0.015114635598683208, 'C': 0.47553458498043283, 'G': 0.21784826185139494, 'T': 0.2915025175694889}, 'S2': {'A': 0.004729062061040121, 'C': 0.6298122080972344, 'G': 0.3216232158555042, 'T': 0.043835513986221375}}
emit_probs sum: [1. 1.]
Iteration 0: log P(x) = -2112604.005103  (improvement inf)
Iteration 1: log P(x) = -1385606.906653  (improvement 726997)
Iteration 2: log P(x) = -1385547.394184  (improvement 59.5125)
Iteration 3: log P(x) = -1385492.718720  (improvement 54.6755)
Iteration 4: log P(x) = -1385442.126586  (improvement 50.5921)
Iteration 5: log P(x) = -1385394.989993  (improvement 47.1366)
Iteration 6: log P(x) = -1385350.779762  (improvement 44.2102)
Iteration 7: log P(x) = -1385309.044824  (improvement 41.7349)
Iteration 8: log P(x) = -1385269.396666  (improvement 39.6482)
Iteration 9: log P(x) = -1385231.497449  (improvement 37.8992)
Iteration 10: log P(x) = -1385195.050877  (improvement 36.4466)
Iteration 11: log P(x) = -1385159.795159  (improvement 35.2557)
Iteration 12: log P(x) = -1385125.497558  (improvement 34.2976)
Iteration 13: log P(x) = -1385091.950200  (improvement 33.5474)
Iteration 14: log P(x) = -1385058.966846  (improvement 32.9834)
Iteration 15: log P(x) = -1385026.380436  (improvement 32.5864)
Iteration 16: log P(x) = -1384994.041247  (improvement 32.3392)
Iteration 17: log P(x) = -1384961.815560  (improvement 32.2257)
Iteration 18: log P(x) = -1384929.584712  (improvement 32.2308)
Iteration 19: log P(x) = -1384897.244474  (improvement 32.3402)
Stopped at max_iter = 20: log P(x) = -1384897.244474
Init probs: {'S1': 0.3696285991132724, 'S2': 0.6303714008867276}
Transition probs: {'S1': {'S1': 0.6676606154867116, 'S2': 0.33233938451328837}, 'S2': {'S1': 0.7101766617638844, 'S2': 0.28982333823611567}}
Emission probs: {'S1': {'A': 0.31360920975646084, 'C': 0.17969268731314586, 'G': 0.16811713397293385, 'T': 0.3385809689574594}, 'S2': {'A': 0.16505881676328588, 'C': 0.36460916581985375, 'G': 0.3868853389315557, 'T': 0.08344667848530465}}

Learned states
  S1: A: 0.314   C: 0.180   G: 0.168   T: 0.339   stay-in-state 0.667661   (avg run 3 bp)
  S2: A: 0.165   C: 0.365   G: 0.387   T: 0.083   stay-in-state 0.289823   (avg run 1 bp)
```


# Successes
Going through the lecture slides, we were able to build attributes based on the steps of Baum-Welch and have an effective run for any number of unknown states. Embedding `print` statements for logging log P(x) and its improvement every run, the model probabilities, and at which iteration and number log P(x) converged was very helpful. Then, we applied this to the Chr 22 dataset. In order for the run to not take days, we had to split the N-free chunks defined in the previous week into windows for processing. That way, the majority of chromosome 22 could be incorporated into the Baum-Welch run, but more efficiently. We started with two hidden states, labeling them S1 and S2 since they have a random start and therefore the states are unknown to us. Previously with Viterbi and Forward-Backwards we worked with the two states CpG and Genomic. But when the model is set to explain tracks that carry no labels, it may not be those two states anymore. In the output shown above under "Learned States", we see the emissions for each base for each state, and how long each state tends to last. In our run, S1 is about 65% A+T, so it’s AT-rich. S2 is about 75% G+C, so it’s GC-rich. S1 lasts about 3 bases and S2 about 1 base. Therefore, we could infer that the two hidden states are GC content and AT content. It would be interesting to see what sorts of unknown states would emerge if running Baum-Welch with 3, 4, or more hidden states.

# Struggles
**Implementation:** A main struggle we had was figuring out how to write this code. I think we had a general understanding of theoretically how this would work from the class lecture, but when we got to our first meeting we all seemed a little stuck on how to even begin. We spent a lot of time discussion and breaking down the individual steps we went over in lecture, and tried to make those into really small pieces to tackle one by one.
**numpy.dirichlet():** For initialization, we used the `numpy.random.dirichlet()` function to impute random numbers for our first guess. We all found this pretty confusing in the begining, and it took us some time to figure out the paramters for this function, and how to apply it to our code.
**Chromosome 22 data:**
We had to seek resources in incorporating the Chr 22 data, since feeding in the chunks would result in an extremely long run time. Splitting into windows was the solution for us. Additionally, upon running the dataset with two unknown hidden states, we had to look into what clues we could `print` to be able to possibly infer what the hidden states are. 

# Personal Reflections
## Yulia
I understood the overall concept of Baum-Welch in class, but I struggled with understanding the details, and how and why the expectation and maximization steps worked the way they did. But after breaking down the formulas for each step with my group, it became easier to understand what needed to be done with the code and how to organize the steps. Running with the test data, it was a relief to see convergence occur and that our model log P(x) was steadily increasing. Incorporating with the Chr 22 data was a bit challenging as there are thousands of N-free chunks compared to the test having 3. Using resources, I was able to create a representative run across windows of chunks of the Chr 22 sequence. This project made me learn a lot, and made me think about how else Baum-Welch could be applied in cases where hidden states are not known. It seems to be a way to pick up naturally occurring patterns in a dataset, even if they aren't labeled yet. When the number of hidden states increases in complexity, how would one be able to deduce what they are?

## Maggie
I found this project to be way more tedious than some of the other projects. It was hard for me to understand where to even begin with this project. I spent time tackling the initilization step, and I ran into issues pretty much everywhere, which I wasn't necessarily expecting. The `numpy.random.dirichlet()` function took me some time to understand and figure out how to implement for our algorithm. One of the biggest roadblocks I think we faced as a team this week was timing. We all seemed to have different schedules that did not line up for meetings, and I think we all could have benefitted from a litle more time polishing this project. 

## Justin
This project was definitely the hardest one so far. While I thought I understood the algorithm at a conceptual level from the lecture, I found it a lot harder to interpret into code than it usually is. I also found the lack of a sample run with results frustrating, because it made checking the code's functionality very difficult. Our group also struggled to find times to meet before Monday, making the time available for actual implementation short. We benefitted from using that meeting time to discuss the conceptual aspects of the algorithm that we didn't fully understand, bouncing questions off each other and thinking through it as a group.

# Generative AI Appendix
Claude AI was used to revise our pseudocode. It was also used to help define what window size and number of windows is best so the full chromosome 22 data could be incorporated with efficient run time. Also, we asked Claude to help with `print` statements of what would be helpful for us to deduce possible hidden states from the Chr 22 Baum Welch run- the emissions/base composition and how long each state lasts.
