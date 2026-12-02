# Introduction

In the previous project, we implemented the Viterbi algorithm, which answers which single hidden path best explains our observation in a given sequence. However, a single best path is not able to tell us how confident we can be in our model overall, no new algorithms are needed.

In this project, we implement three algorithms to try to understand how likely the observations are under the current model at all, and how confident we are that an observation _i_ can be found at position _t_, given everything we have observed.

The three algorithms that we wrote to accomplish this were:

- **Forward:** gives the joint probability after seeing the first _t_ observationsand being in the current state _i_ at time _t_. 
    
- **Backwards:** gives the probability of the remaining observations (working backwards) that we are in state _i_ and seeing observation _t_.
    
- **Forwards-Backwards:** combines the Forward and Backwards, to account for all observations before and after _t_ to find the probability of being in state _i_ at that time. This part is normalized by dividing by `P(x)`—the total probability from the Forward and Backwards algorithms.


## Key features of these algorithms:

**Joint Probability calculation:** The Forward algorithm uses join probability, measuring the chance that these observations are seen in the entire sample space.

**Conditional Future calculation:** The Backwards algorithm uses conditional future probability to computer the probability of future observations given the current state.

**Posterior Marginals:** The Forward-Backwards algorithm combines joint and conditional future probabilities to give the probability of being in each state given the entire observation sequence.

## Considerations:
**Underflow:** Like in Viterbi, logspace is used to avoid the problem of underflow: multiplying decimals creates infitely smaller decimals, and can quickly reach the smallest possible floating point number, Logspace is used to effectively compare probabilities that may be small enough to be considered equal to `0` in floating point. The `Numpy` function `logaddexp` is used to add log probabilities for this project.

**Validation:** Since the Forward and Backwards algorithms compute the same probability `P(x)` from opposite ends, this can be used as a validation check.

**Time complexity:** O(N * K^2), where N is the length of the sequence, and K is the number of states


## Algorithm Structure:
**Forward:** 
- Initialize with initial probabilities and first observation
- Recursively calculate joint probabilities by summing over all possible previous states
- Compute total sequence probability by summing the final column

**Backwards:**
- Initialize final position with `1`for all states
- Recursively calculate conditional probabilities, working backwards from the end of the sequence to the beginning
- Combine with initial probabilities to get overall sequence likelihood

*Note:* The overall probabiltiy `P(x)` for both Forward and Backwards algorithms should be (nearly) equal

**Forwards-Backwards:**
- Calculate forward and backwards matrices (using previous algorithms)
- Combine matrices to computer posterior marginal probability for each state at each position
- Normalize (divide by `P(x)`)

## Data used:
We used the toy dataset on the canvas page to test our forwards-backwards algorithms. In addition, we made corrections to accommodating the Chr 22 CpG dataset previously attempted in the Viterbi section. These corrections include changing the recursion classes to `for` loops instead of recursion and ignoring 'N' bases in the sequence while maintaining chromosome position. For context, we chose to work on the chromosome 22 dataset because 1) it is one of the smaller human chromosomes, which makes it computationally easier to work with, and 2) its CpG islands stretches are well-characterized in a separate file found on UCSC titled 'cpgislandExt_1.txt'. We created a function to calculate the probabilities from the chr22.fa and CpG island file, and then created functions to run forward-backwards and Viterbi by chunk (since we did not get the chance to run the Viterbi before).  

# Pseudocode
```
FORWARD_RECURSION(self, seq, prob_matrix):
    # Fill in one column per remaining position
    for next_pos = len(prob_matrix) to len(seq) - 1:
        prev = prob_matrix[next_pos - 1]
        probs = {}
        for state in self.states:
            # Score of arriving from each possible previous state (prev_state)
            incoming_scores = []
            for prev_state in self.states:
                # add to prev_score, take trans prob into account
                incoming_scores.append( prev[prev_state] + self.log_trans[prev_state][state] )
            # sum over all previous states, take emit prob into account
            probs[state] = logaddexp.reduce(incoming_scores) + self.log_emit[state][seq[next_pos]]
        # store column
        prob_matrix.append(probs)

    return prob_matrix


BACKWARD_RECURSION(self, seq, prob_matrix):
    # work backwards through columns
    # from len - 2 (since we already know column at len - 1 are 1s)
    # to 0
    for prev_pos = len(prob_matrix) - 2 down to 0:
        next = prob_matrix[prev_pos + 1]
        probs = {}
        for state in self.states:
            # Score outgoing to next state
            outgoing_scores = []
            for next_state in self.states:
                # sum trans prob, emit prob, and next emission prob
                # append to outgoing
                outgoing_scores.append( self.log_trans[state][next_state]
                                        + self.log_emit[next_state][seq[prev_pos + 1]]
                                        + next[next_state] )
            # sum all outgoing scores and add to probs at current state
            probs[state] = logaddexp.reduce(outgoing_scores)
        # store
        prob_matrix[prev_pos] = probs

    return prob_matrix


FORWARD(self, seq):
    # Initialization (same as Viterbi)
    prob_matrix = self._initialize_matrix(seq)
    # Recursion (sum over previous states instead of max)
    prob_matrix = self.forward_recursion(seq, prob_matrix)
    # Termination: total probability of the sequence, summed over the final column
    log_px = logaddexp.reduce( values of prob_matrix[-1] )

    return prob_matrix, log_px


BACKWARD(self, seq):
    # initialization is 1 --> log(1) = 0
    prob_matrix = [None] * len(seq)
    prob_matrix[len(seq) - 1] = { state: 0.0 for state in self.states }
    # recursion
    prob_matrix = self.backward_recursion(seq, prob_matrix)
    # Termination: start probabilities and first emission
    term = []
    for state in self.states:
        term.append( self.log_init[state] + self.log_emit[state][seq[0]] + prob_matrix[0][state] )
    # sum
    log_px = logaddexp.reduce(term)

    return prob_matrix, log_px


FORWARD_BACKWARD(self, seq):
    # two arrays and P(x) inputs, outputs final array
    # Call forward and backward algorithms
    forward_matrix, forward_px = self.forward(seq)
    backward_matrix, backward_px = self.backward(seq)

    # Throw error if P(x) isn't the same
    if forward_px is not close to backward_px (rel_tol = 1e-9):
        raise ValueError("Forward P(x) does not match backward P(x)")

    # Create final array
    probs = list of len(seq) empty dicts

    # Iterate through forward and backward matrices together while tracking position
    for i = 0 to len(seq) - 1:
        fwd_column = forward_matrix[i]
        bwd_column = backward_matrix[i]
        for state in self.states:
            # Add to probs for each state at each pair of columns
            # Use addition and subtraction instead of multiplication and division
            # because working with log probs
            probs[i][state] = exp( (fwd_column[state] + bwd_column[state]) - forward_px )

    return probs
```

# Testing with Toy Dataset
Example for testing algorithms:
```
# Example observation sequence
obs = "ATGCAA"

# Example initial probabilities (probability of starting in each state: E := Exon, I := Intron)
init_probs = {
    "E": 0.6,
    "I": 0.4
}

# Example transition probabilities (probability of moving from one state to another)
trans_probs = {
    "E": {"E": 0.8, "I": 0.2},
    "I": {"E": 0.3, "I": 0.7}
}

# Example emission probabilities (probability of observing a symbol in a given state)
emit_probs = {
    "E": {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3},
    "I": {"A": 0.1, "C": 0.4, "G": 0.4, "T": 0.1}
}
```

Code to run Toy Dataset:
```
toy_hmm = HiddenMarkovModel(init_probs, trans_probs, emit_probs)
prob_matrix, log_px = toy_hmm.forward(obs)
print("Forward:")
print(f"log P(x) for 'ATGCAA': {log_px}")
print(f"P(x) for 'ATGCAA': {math.exp(log_px)}")
prob_matrix_back, log_px_back = toy_hmm.backward(obs)
print("Backward:")
print(f"log P(x) for 'ATGCAA': {log_px_back}")
print(f"P(x) for 'ATGCAA': {math.exp(log_px_back)}")
probs = toy_hmm.forward_backward(obs)
print("Forward-Backward:")
print(f"Probabilities: {probs}")
```

Output from our test:
```
Forward:
log P(x) for 'ATGCAA': -8.623461496768254
P(x) for 'ATGCAA': 0.00017983667199999965
Backward:
log P(x) for 'ATGCAA': -8.623461496768252
P(x) for 'ATGCAA': 0.00017983667199999998
Forward-Backward:
Probabilities: [{'E': 0.8639134959081107, 'I': 0.1360865040918909}, {'E': 0.83592009531849, 'I': 0.16407990468151049}, {'E': 0.5806057620995131, 'I': 0.41939423790048874}, {'E': 0.5806057620995131, 'I': 0.419394237900488}, {'E': 0.83592009531849, 'I': 0.1640799046815102}, {'E': 0.8639134959081092, 'I': 0.1360865040918909}]
```
# Testing with Chr22 Dataset
Code to run Dataset:
```
FUNCTION split_n_free_chunks(sequence, min_length = 200)
    // Break the chromosome into stretches that contain only A, C, G, T
    chunks ← empty list
    FOR each unbroken run of A/C/G/T in sequence
        IF length of run ≥ min_length THEN
            add (start position of run, run) to chunks
        END IF
    END FOR
    RETURN chunks
END FUNCTION

// FORWARD-BACKWARD DRIVER

// 1. Train the model
init_probs, trans_probs, emit_probs ← train_cpg_hmm(chr22 FASTA, UCSC CpG island file)
chr22_hmm ← new HiddenMarkovModel(init_probs, trans_probs, emit_probs)

// 2. Print the trained parameters
PRINT the model's states
FOR each state
    PRINT P(start in state)
END FOR
FOR each from_state, FOR each to_state
    PRINT P(to_state | from_state)
END FOR
FOR each state
    PRINT P(A), P(C), P(G), P(T) for that state, and its GC content (P(G) + P(C))
END FOR

// 3. Load the sequence and remove N gaps
sequence ← all non-header lines of the FASTA, joined and uppercased
PRINT length of sequence
chunks ← split_n_free_chunks(sequence)
PRINT number of chunks and total bases they cover

```
Output from Chr22:
```
Model built with states: ['I', 'G']

Initial probabilities
  I: 0.0151
  G: 0.9849

Transition probabilities
  I -> I: 0.998751
  I -> G: 0.001249
  G -> I: 0.000019
  G -> G: 0.999981

Emission probabilities
  I: A: 0.1469   C: 0.3533   G: 0.3529   T: 0.1469   (GC = 70.6%)
  G: A: 0.2669   C: 0.2321   G: 0.2343   T: 0.2666   (GC = 46.6%)

Loaded chr22: 50,818,468 bases

Loaded chr22: 50,818,468 bases -> 48 N-free chunks (39,159,777 bases)

Predicted CpG islands: 7350
  chr22:10,520,203-10,520,862  (659 bp)
  chr22:10,525,514-10,527,955  (2,441 bp)
  chr22:10,536,947-10,537,087  (140 bp)
  chr22:10,571,553-10,572,843  (1,290 bp)
  chr22:10,628,249-10,629,668  (1,419 bp)
  chr22:10,631,000-10,635,956  (4,956 bp)
  chr22:10,636,436-10,638,054  (1,618 bp)
  chr22:10,698,815-10,700,010  (1,195 bp)
  chr22:10,741,342-10,742,476  (1,134 bp)
  chr22:10,849,909-10,850,443  (534 bp)

```

# Successes
Based on the peer review comments from the Viterbi week (thank you guys) we were able to make several corrections and improvements by creating TODO blocks. Some of the key ones are listed here revised:
```
#TODO: add error checking to check P(x) in forward and in backwards is equal ✔
#TODO: pulling matrix setup into its own reusable method, because Viterbi and forward start identically. ✔
#TODO: handle recursion limit failing on longer sequences - change to a for loop ✔
#TODO:  converting all the probabilities to logs once in __init__ and storing them, instead of calling math.log inside the loop. ✔
#TODO: handle chr22 N regions by running Viterbi and Forward-backwards with the non-N chunks of sequence, retaining the correct positions. ✔
```
We also started utilizing np.logaddexp.reduce for the forward and backwards part of the HMM class. This is important because when calculating the values in the array in log space, when multiplication becomes addition, we must account for the cases where we have to sum logs that aren't multiplication. This tool from the numpy library was the fix to solve this issue. 

Building the functions for `forward_recursion(), backward_recursion(), forward(), backward(), forward_backward()` felt relatively straightforward given we had a good grasp on how the process works and details to account for based on the lecture. After Viterbi, writing the code for these functions felt smoother.

Another success is that we got an ideal output for the Forward-Backwards algorithm, where the P(x) probabilities are the same in both forward and backwards, and the final normalized Forwards-Backwards array looks complete with columns summing to 1. We also got results for the Chr22 CpG island predictions finally, for both Viterbi and Forward-Backwards. Previously we were only able to calculate the emission, transition, and initial probabilities of the model.

# Struggles
Incorporating the Chr 22 Dataset was definitely a challenge for us. Although several options for incorporating or not incorporating 'N' segments in the fasta file were discussed, we decided to stick with our initial plan to divide non-N segments into chunks, while retaining the chromosome position so that CpG and Genomic region frames could be maintained. When running Forward-Backwards in the driver program, we found that there were a total of 48 N-free chunks. This model predicted 7350 CpG islands in chromosome 22. We were also able to run the Viterbi with Chr22, and that method predicted 3926 CpG islands in chromosome 22. The real number of CpG islands in chr 22 based on the UCSC text file was 737. We are still not sure why the number of predictions was far higher than the actual amount in both Forward-Backwards and Viterbi. For next steps, we aim to explore why both methods overpredict islands and see what modifications we can make to accurately incorporate the Chr22 data. It would also be interesting to evaluate if all the 737 real islands were included in predictions for both methods. 


# Personal Reflections
## Yulia
I felt I had a much better understanding of the concepts this time due to the lecture, and also a better sense of organization with our notebook. Making TODO chunks based on our brainstormed new tasks and peer review comments helped immensely to ensure we did not forget anything. We made lots of progress in general readability and reproducibility edits to our HMM class, building the forward-backwards attributes in the class, building functions to incorporate the Chr22 data, and having a successful run of the CpG predictions from both Forward-Backwards and Viterbi. Incorporating Chr 22 still remains to be a challenge, as both methods overpredict islands. We will think on improvements when working on the next phase of the project with Baum Welch. Our team was able to collaborate both synchronously and asynchronously, collaborating on ideas and staying on track with objectives. 

## Maggie
I thought these algorithms were honestly fun to implement. I feel like I (and my group members) had a good understanding of Viterbi, which really helped us with the Forwards algorithm implementation. One part I struggled a bit with was implementing the backwards recursion. It took me some time re-reading notes and going through the class lecture to understand how to even go about implementing this, and then some additional de-bugging with my teammates. Specifically, ending the backwards recursion with the initial probabiltieis at the initial state kind of threw me for a loop in the beginning stages of this algorithm. My teammates and I were all stretched a little thin on time during this project, so we didn't have as many synchronous meetings where we could code together, but we did a great job helping each other out and communicating what still needed to be done. 

## Justin
I found this project more difficult than previous ones, as I had to miss the lecture for it due to a personal emergency. Despite this, I was able to go through the Canvas assignment and understand the algorithm and how it works, with Maggie and Yulia correcting small mistakes I made that were mentioned in class. I found implementing these algorithms with the chr22 sequence to be the harder part of this project. The chr22 dataset is extremely large and has long stretches of Ns, which should not be considered in the HMM. Working with this dataset was challenging but rewarding when it finally worked.

# Generative AI Appendix
Claude AI was used to help revise our pseudocode.
