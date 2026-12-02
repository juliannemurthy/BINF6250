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

# Successes
Description of the team's learning points

# Struggles
Description of the stumbling blocks the team experienced

# Personal Reflections
## Group Leader
Group leader's reflection on the project

## Maggie
I thought these algorithms were honestly fun to implement. I feel like I (and my group members) had a good understanding of Viterbi, which really helped us with the Forwards algorithm implementation. One part I struggled a bit with was implementing the backwards recursion. It took me some time re-reading notes and going through the class lecture to understand how to even go about implementing this, and then some additional de-bugging with my teammates. Specifically, ending the backwards recursion with the initial probabiltieis at the initial state kind of threw me for a loop in the beginning stages of this algorithm. My teammates and I were all stretched a little thin on time during this project, so we didn't have as many synchronous meetings where we could code together, but we did a great job helping each other out and communicating what still needed to be done. 

## Justin
I found this project more difficult than previous ones, as I had to miss the lecture for it due to a personal emergency. Despite this, I was able to go through the Canvas assignment and understand the algorithm and how it works, with Maggie and Yulia correcting small mistakes I made that were mentioned in class. I found implementing these algorithms with the chr22 sequence to be the harder part of this project. The chr22 dataset is extremely large and has long stretches of Ns, which should not be considered in the HMM. Working with this dataset was challenging but rewarding when it finally worked.

# Generative AI Appendix
Claude AI was used to help revise our pseudocode.
