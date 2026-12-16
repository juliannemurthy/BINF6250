# Option A: Profile hidden Markov models

# Introduction
For this project, we will extend the given `HMM.py` file to build a Profile HMM. A Profile HMM is designed to take in a multiple sequence alignment to capture specific protein position-specific patterns. From the multiple sequence alignment, we will be able to identify which sequences are conserved, which allow substitutions, and where idels (insertions or delitions) usually occur. To do this, each column of alignment gets its own set of hidden states, instead of one set of hidden states for the sequence (like we have previously done). 

# Algorithm Design
A profile HMM is designed to take into account a specific motif. Each column will have three state options according to how the sequence lines up with the motif.
- **Match:** state M(i). Emission from this state will be the currect states amino acid residue. In this case, a match does *not* mean the residues have to match, but rather there is not an insertion or deletion at this position.

    *Note: We will always end on a match state*

- **Insertion:** state I(i). Emission from this state will the the residue that is inserted. It will reflect extra amino acid residues found in the sequence compared to the motif sequence between positions `i` and `i+1`.
- **Deletion:** state D(i). There is *no* emission from a deletion state, and position `i` in the sequence will be skipped.
- **Begin state:** Where model starts. Emits nothing, just transitions to first position's states.
- **End state:** Where model ends. Can be reached from any state in the final column. 

![Alt text](images/states_overview.png)
(Durand et al, 2019)

# Steps
**1. Training alignment**

Multiple homologous sequences are aligned. Determine the consensus length, which will be the number of conserved columns (or number of Match states). In the example below, the consensus length is 3 because that is how many columns there could be a match state in.

![Alt text](images/step1.png)


**2. Assign states to columns**

For each column, we determine whether we will have a match or insertion state. We compare percentages of gaps at each position: if it is <= 50% it will be a match, if it >50% it will be a gap. For example, at position 1 over all the sequences, the possible residues are: V,V,V,I (shown below) which will give us a percentage of 0%, meaning it will be catagorized as a match state. But in position 3, the possible residues are: -,-,-,A giving us a percentage of 75%, menaing that will be an insertion state.

![Alt text](images/step2.png)


**3. Label each sequence**

Label each position according the states previously assigned. For example, the original sequence `VG--H` would be labeled as: V(M1) G(M2) H(M3).

Deletions are labeled once. For example, the second sequence `V---N` would be labeled as: V(M1) -(D2) N(M3)

The third sequence `VE--D` would be labeled similarly: V(M1) E(M2) D(M3)

Insertions are labeled each time they appear. The final sequence `IAAND` would be labeled as: I(M1) A(M2) A(I2) D(I2) N(M3)


**4. Calculate Emission probabilities for Match states**

We count residue frequencies at each position and divide by the total number of sequences to determine probabilities of different residues at each match position. Make sure to apply a pseudocount here to avoid any zero probabilities (anything we didn't see in training but could see in testing).


**5. Compute Insertion state emissions**

Insertions states will use background distribution (not specific positions). All amino acid residues across all sequences are counted, and divided by the total number of amino acid residues found in total to determine overall probability of seeing them in the sequence, disregarding the position they are seen at. A psuedocount is added here as well to avoid zero probabilties.


**6. Compute Transition state emissions**

Count all transitions from each states in the labeled sequence, and then normalize by dividing by number of sequences. We will add a pseudocount here as well. 

Example for M(1): 


![Alt text](images/step6.png)

Total number transitions = 3, total number sequences = 4

Continue this scoring for the rest of the states. 


**7. Complete parameter table for emission states**

Fill a table with top emissions for each state. This will allow us to score new sequences or continue with further training of the pHMM.


# Considerations
- **State Architecture:** THis will be the most significant difference from previous HMM projects. pHMMs have states for each position (Match, Insertion, Deletion). These states will be hard-coded, and will follow a strict left to right directionality.
- **Underflow:** As with previous projects, using `log` prevents the issue of underflow.
- **Deletion states are silent:** Deletion states are silent and will not emit anything. 
- **Zero Probabilities:** As with previous projects, a pseudocount will be added to avoid zero probabilities wich are unrecoverable.
- **Emission Probabilities (Background vs Position Specific):** In typical HMMs, each state will have its own emission probabilities that are position specific. In profile HMMs, match states will continue to get position specific states, but insertion states will get a background probability (using global amino acid frequency across all training sequences).


# Pseudocode
Put pseudocode in this box:

```
CLASS ProfileHMM (extends HMM)

FUNCTION __init__(self, profile_length=0, alphabet="ACDEFGHIKLMNPQRSTVWY", **parent_options):
    self.profile_length <- profile_length
    state_names <- build_states(profile_length)
    run the parent's setup with alphabet, hidden_states = state_names, and parent_options

FUNCTION hidden_states (getter):
    return self._hidden_states

FUNCTION hidden_states (setter)(self, state_names):
    self._hidden_states <- list(state_names)      // keeps multi-character names as a list

FUNCTION build_states(self, profile_length):
    state_names <- ["Begin", "I0"]
    for column_number in 1 ... profile_length (inclusive):
        add M(column_number), I(column_number), D(column_number) to state_names
    add "End" to state_names
    return state_names

FUNCTION initialize_from_msa(self, aligned_sequences, pseudocount=1):
    column_labels <- classify_columns(aligned_sequences)
    profile_length <- number of "match" labels in column_labels
    hidden_states <- build_states(profile_length)

    state_paths <- empty list
    for each aligned_sequence in aligned_sequences:
        add sequence_to_state_path(aligned_sequence, column_labels) to state_paths

    emission <- estimate_emissions_msa(aligned_sequences, state_paths, pseudocount)
    transition <- estimate_transitions_msa(aligned_sequences, pseudocount)

    for each state_name in hidden_states:
        init_probs[state_name] <- 1.0 if state_name is "Begin", otherwise 0.0

FUNCTION classify_columns(self, aligned_sequences, gap_threshold=0.5):
    alignment_length <- length of the first aligned sequence
    if any sequence has a length different from alignment_length:
        raise error "All aligned sequences must be the same length"
    column_labels <- empty list
    for column_index in 0 ... alignment_length - 1:
        column_characters <- character at column_index in every sequence
        gap_fraction <- (number of "-" in column_characters) / (number of characters in column_characters)
        if gap_fraction > gap_threshold:
            add "insert" to column_labels
        otherwise:
            add "match" to column_labels
    return column_labels

FUNCTION sequence_to_state_path(self, aligned_sequence, column_labels):
    state_path <- [("Begin", none)]
    match_column_number <- 0
    for each (character, column_label) pair across aligned_sequence and column_labels:
        if column_label is "match":
            match_column_number <- match_column_number + 1
            if character is "-":
                add ("D" + match_column_number, none) to state_path
            otherwise:
                add ("M" + match_column_number, character) to state_path
        otherwise if character is not "-":                  // insert column with a residue
            add ("I" + match_column_number, character) to state_path
        // insert column with a gap: nothing is added
    add ("End", none) to state_path
    return state_path

FUNCTION normalize_counts(observed_counts, possible_outcomes, pseudocount):
    for each outcome in possible_outcomes:
        padded_counts[outcome] <- observed_counts[outcome] (0 if never observed) + pseudocount
    total_count <- sum of all padded_counts
    for each outcome in possible_outcomes:
        probability[outcome] <- padded_counts[outcome] / total_count
    return probability

FUNCTION allowed_next_states(self, state_name):
    if state_name is "End":
        return empty list
    if state_name is "Begin":
        column_number <- 0
    otherwise:
        column_number <- number part of state_name
    if column_number equals profile_length:
        return ["End", I(column_number)]
    return [M(column_number + 1), I(column_number), D(column_number + 1)]

FUNCTION estimate_emissions_msa(self, aligned_sequences, state_paths, pseudocount=1):
    emit_probs <- empty table

    // Match states: count what each M state emitted across all paths
    match_counts <- empty table
    for each state_path in state_paths:
        for each (state_name, residue) in state_path:
            if state_name starts with "M":
                match_counts[state_name][residue] <- match_counts[state_name][residue] + 1
    for column_number in 1 ... profile_length:
        emit_probs[M(column_number)] <- normalize_counts(match_counts[M(column_number)], alphabet, pseudocount)

    // Insert states: one shared background distribution from every residue
    background_counts <- empty table
    for each aligned_sequence in aligned_sequences:
        for each character in aligned_sequence:
            if character is not "-":
                background_counts[character] <- background_counts[character] + 1
    background_distribution <- normalize_counts(background_counts, alphabet, pseudocount)
    for insert_number in 0 ... profile_length:
        emit_probs[I(insert_number)] <- copy of background_distribution

    // Silent states emit nothing
    for each state_name in hidden_states:
        if state_name starts with "D" or is "Begin" or "End":
            emit_probs[state_name] <- probability 0.0 for every residue in alphabet

    return emit_probs

FUNCTION estimate_transitions_msa(self, aligned_sequences, pseudocount=1):
    column_labels <- classify_columns(aligned_sequences)

    // Count transitions from the alignment
    transition_counts <- empty table
    for each aligned_sequence in aligned_sequences:
        state_names <- state names from sequence_to_state_path(aligned_sequence, column_labels)
        for each (current_state, next_state) in consecutive pairs of state_names:
            transition_counts[current_state][next_state] <- transition_counts[current_state][next_state] + 1

    // Convert counts to probabilities
    trans_probs <- empty table
    for each state_name in hidden_states:
        trans_probs[state_name] <- empty table
        observed_next_states <- every next state counted after state_name
        topology_permitted <- states in allowed_next_states(state_name) that are not in observed_next_states
        candidate_next_states <- observed_next_states + topology_permitted
        for each next_state in candidate_next_states:
            outgoing_weight[next_state] <- transition_counts[state_name][next_state] (0 if none) + pseudocount
        if candidate_next_states is not empty:
            total_weight <- sum of outgoing_weight
            for each next_state in candidate_next_states:
                trans_probs[state_name][next_state] <- outgoing_weight[next_state] / total_weight
    return trans_probs

FUNCTION safe_log(self, probability):
    if probability > 0:
        return log(probability)
    return -infinity

FUNCTION log_sum_exp(self, log_values):
    largest <- maximum of log_values (-infinity if log_values is empty)
    if largest is -infinity:
        return -infinity
    return largest + log( sum of exp(log_value - largest) for each log_value )

FUNCTION forward(self, query_sequence):
    query_length <- length of query_sequence

    // Previous states with a transition into each state
    incoming_states <- empty list for every state in hidden_states
    for each (previous_state, next_probs) in trans_probs:
        for each next_state in next_probs:
            add previous_state to incoming_states[next_state]

    forward_log <- table with rows 0 ... query_length and one entry per state, every entry -infinity
    forward_log[0]["Begin"] <- 0.0                          // log(1)

    for query_position in 0 ... query_length:
        for each state_name in hidden_states, in order (left to right):
            if state_name is "Begin" or "End":
                skip
            if state_name starts with "D":
                predecessor_position <- query_position      // silent: consumes no residue
            otherwise if query_position is 0:
                skip                                        // emitting state needs a residue
            otherwise:
                predecessor_position <- query_position - 1

            log_probabilities <- empty list
            for each previous_state in incoming_states[state_name]:
                add forward_log[predecessor_position][previous_state] + safe_log(trans_probs[previous_state][state_name]) to log_probabilities
            incoming_log <- log_sum_exp(log_probabilities)

            if state_name starts with "D":
                forward_log[query_position][state_name] <- incoming_log
            otherwise:
                residue_here <- query_sequence[query_position - 1]
                forward_log[query_position][state_name] <- incoming_log + safe_log(emit_probs[state_name][residue_here])

    // End is silent: it follows the last residue without consuming one
    end_log_probabilities <- empty list
    for each previous_state in incoming_states["End"]:
        add forward_log[query_length][previous_state] + safe_log(trans_probs[previous_state]["End"]) to end_log_probabilities
    total_log_probability <- log_sum_exp(end_log_probabilities)

    return exp(total_log_probability), forward_log

FUNCTION viterbi(self, query_sequence):
    query_length <- length of query_sequence

    incoming_states <- (same construction as in forward)

    // each entry holds (best_log_score, best_previous_state, best_previous_position)
    viterbi_log <- table with rows 0 ... query_length and one entry per state, every entry (-infinity, none, none)
    viterbi_log[0]["Begin"] <- (0.0, none, none)

    for query_position in 0 ... query_length:
        for each state_name in hidden_states:
            if state_name is "Begin" or "End":
                skip
            if state_name starts with "D":
                predecessor_position <- query_position
            otherwise if query_position is 0:
                skip
            otherwise:
                predecessor_position <- query_position - 1

            best_log_score <- -infinity
            best_previous_state <- none
            for each previous_state in incoming_states[state_name]:
                candidate_log_score <- viterbi_log[predecessor_position][previous_state].best_log_score
                                       + safe_log(trans_probs[previous_state][state_name])
                if candidate_log_score > best_log_score:
                    best_log_score <- candidate_log_score
                    best_previous_state <- previous_state

            if state_name does not start with "D":
                residue_here <- query_sequence[query_position - 1]
                best_log_score <- best_log_score + safe_log(emit_probs[state_name][residue_here])

            viterbi_log[query_position][state_name] <- (best_log_score, best_previous_state, predecessor_position)

    // Termination: choose the best state to leave for End
    current_state <- none
    best_end_log_score <- -infinity
    for each previous_state in incoming_states["End"]:
        end_log_score <- viterbi_log[query_length][previous_state].best_log_score + safe_log(trans_probs[previous_state]["End"])
        if end_log_score > best_end_log_score:
            best_end_log_score <- end_log_score
            current_state <- previous_state
    current_position <- query_length

    // Traceback: follow stored predecessors; deletion states keep the same position
    state_path <- empty list
    while current_state is not "Begin":
        add current_state to state_path
        (_, previous_state, previous_position) <- viterbi_log[current_position][current_state]
        current_state <- previous_state
        current_position <- previous_position
    return state_path reversed

FUNCTION baum_welch(self, training_sequences, max_iterations=100, convergence_threshold=1e-6):
    previous_log_likelihood <- -infinity

    for iteration_number in 1 ... max_iterations:
        // Expectation: posteriors for every training sequence under the current parameters
        posteriors, forward_tables, backward_tables <- empty lists
        for each training_sequence in training_sequences:
            forward_table <- forward_table(training_sequence)
            backward_table <- backward_table(training_sequence)
            add forward_table to forward_tables
            add backward_table to backward_tables
            add compute_posterior(forward_table, backward_table) to posteriors

        // Maximization
        reestimate_transitions(forward_tables, backward_tables, training_sequences)
        reestimate_emissions(posteriors, training_sequences)

        current_log_likelihood <- 0.0
        for each training_sequence in training_sequences:
            current_log_likelihood <- current_log_likelihood + safe_log(forward(training_sequence).probability)

        if |current_log_likelihood - previous_log_likelihood| < convergence_threshold:
            print "Converged after", iteration_number, "iterations"
            return True
        previous_log_likelihood <- current_log_likelihood

    print "Did not converge in", max_iterations, "iterations"
    return False

// Supporting procedures

FUNCTION forward_table(self, sequence):
    (_, table) <- forward(sequence)
    return table

FUNCTION backward_table(self, query_sequence):
    query_length <- length of query_sequence

    // Next states each state has a transition into
    outgoing_states <- empty list for every state in hidden_states
    for each (previous_state, next_probs) in trans_probs:
        for each next_state in next_probs:
            add next_state to outgoing_states[previous_state]

    backward_log <- table with rows 0 ... query_length and one entry per state, every entry -infinity
    backward_log[query_length]["End"] <- 0.0

    for query_position in query_length down to 0:
        for each state_name in hidden_states, in reverse order (right to left):
            if state_name is "End":
                skip

            log_probabilities <- empty list
            for each next_state in outgoing_states[state_name]:
                if next_state starts with "D" or is "End":
                    successor_position <- query_position       // silent: no residue consumed
                    emission_log_prob <- 0.0
                otherwise if query_position equals query_length:
                    skip                                       // no residue left to emit
                otherwise:
                    successor_position <- query_position + 1
                    next_residue <- query_sequence[query_position]
                    emission_log_prob <- safe_log(emit_probs[next_state][next_residue])

                add safe_log(trans_probs[state_name][next_state]) + emission_log_prob
                    + backward_log[successor_position][next_state] to log_probabilities

            backward_log[query_position][state_name] <- log_sum_exp(log_probabilities)

    return backward_log

FUNCTION compute_posterior(self, forward_table, backward_table):
    log_probability <- backward_table[0]["Begin"]            // log P(sequence | model)

    posterior <- empty list
    for position in 0 ... number of rows in forward_table - 1:
        for each state_name in hidden_states:
            log_posterior <- forward_table[position][state_name] + backward_table[position][state_name] - log_probability
            row[state_name] <- exp(log_posterior)
        add row to posterior
    return posterior

FUNCTION reestimate_emissions(self, posteriors, sequences, pseudocount=1):
    (Developed by Claude for testing purposes)

FUNCTION reestimate_transitions(self, forward_tables, backwards_tables, sequences, pseudocount=1):
    (Developed by Claude for testing purposes)
```
# Outputs
## MSA Initialization Output driver code
```
training_alignment1 = read_aligned_fasta("/Users/juliannemurthy/Downloads/phmm_train_motif1.fasta")
print(training_alignment1)   

# Build the model and estimate alignment params
profile_model = ProfileHMM()
profile_model.initialize_from_msa(training_alignment1)
print(profile_model.emit_probs["M1"])

print(" ")
# Try for second example dataset as well
training_alignment2 = read_aligned_fasta("data/phmm_train_motif2.fasta")
print(training_alignment2) 
profile_model.initialize_from_msa(training_alignment2)
print(profile_model.emit_probs["M1"])
```
## Output
```
['VG--H', 'V---N', 'VE--D', 'IAADN']
{'A': 0.041666666666666664, 'C': 0.041666666666666664, 'D': 0.041666666666666664, 'E': 0.041666666666666664, 'F': 0.041666666666666664, 'G': 0.041666666666666664, 'H': 0.041666666666666664, 'I': 0.08333333333333333, 'K': 0.041666666666666664, 'L': 0.041666666666666664, 'M': 0.041666666666666664, 'N': 0.041666666666666664, 'P': 0.041666666666666664, 'Q': 0.041666666666666664, 'R': 0.041666666666666664, 'S': 0.041666666666666664, 'T': 0.041666666666666664, 'V': 0.16666666666666666, 'W': 0.041666666666666664, 'Y': 0.041666666666666664}
 
['MALW-K', 'MALWAK', 'M--WAK', 'MAL-AA', 'MALWEK']
{'A': 0.04, 'C': 0.04, 'D': 0.04, 'E': 0.04, 'F': 0.04, 'G': 0.04, 'H': 0.04, 'I': 0.04, 'K': 0.04, 'L': 0.04, 'M': 0.24, 'N': 0.04, 'P': 0.04, 'Q': 0.04, 'R': 0.04, 'S': 0.04, 'T': 0.04, 'V': 0.04, 'W': 0.04, 'Y': 0.04}

```

## Output driver code
```
test_sequences = read_aligned_fasta("data/phmm_test_sequences.fasta")

# Score and align each test sequence
for sequence in test_sequences:
    probability, _ = profile_model.forward(sequence)
    print(sequence, probability, profile_model.viterbi(sequence))

# Train with Baum-Welch on the training sequences, removing gaps
training_sequences = [aligned_sequence.replace("-", "") for aligned_sequence in training_alignment1]
profile_model.baum_welch(training_sequences)
```

## Output
```
VGQDH 2.3473370353748925e-07 ['M1', 'M2', 'I2', 'I2', 'M3']
VGEDH 4.2726652481992004e-07 ['M1', 'M2', 'I2', 'I2', 'M3']
IALDN 2.0896913966457718e-07 ['M1', 'M2', 'I2', 'I2', 'M3']
MKTRP 6.149104142535111e-09 ['M1', 'M2', 'I2', 'I2', 'M3']
AAAAA 2.238400021646686e-07 ['M1', 'M2', 'I2', 'I2', 'M3']
WQERT 1.1200043400638401e-08 ['M1', 'M2', 'I2', 'I2', 'M3']
Converged after 71 iterations

```


# Successes
- **Biological relevance:** After working through the HTML and discussing, we were able to parse out what the output of the program represents, and real-life use cases. In the beginning, we got a little caught up in understanding each step and after our first run through of the worked example we all had to take a tep back and determine what we needed to output, and the goal of the project. Being able to talk through it all together on a call was really helpful for the broad understanding we needed to start this project.
- **Outputs** After writing the class code, we were able to have successful runs of the two training aligned sequences with initializing MSA, Viterbi, Forward, and the unaligned sequences with Baum-Welch. In the first output, the emission estimates are as expected. For example, in M1 of motif 1, V = 0.167, I = 0.083, everything else = 0.042. This makes sense since column 1 is V, V, V, I. The second output is based off the motif 1 model. We scored and aligned each test sequence, outputting the forward probability and the viterbi path. It was also ran on Baum-Welch, where it converged after 71 iterations. 

# Struggles
- **Deletion states:** When we were working the the HTML, we all were initially confused on how the deletion state emmitted nothing. We spent time talking through this particular part and how we would being implementing this.
- **Inheritance changes:** There were many changes that had to be done to accommodate inheritance of HMM.py. We chose to do inheritance of the class in the notebook rather than editing the HMM.py directly, so we could document the changes made in a more clear way while keeping the original intact. The profileHMM breaks three assumption the parent class carried: 1) State names are single characters (had to change since we had two characters like M1 or I3), 2) Every state emits a residue (we have silent states like the deletions), 3) Every state can transition to every other state. What we reused from the parent was the constructor through `super().__init__()`, the `init_probs` setter, and the `forward` formats. We had to make lots of overrides though, such as `hidden_states` setter that keeps the states separated properly in a list, and setting `self._emission` and `self._transition` directly since the parent reject any table where a state doesn't emit across the full alphabet, which silent states and End don't satisfy. We also had to override more with forward, viterbi, and Baum-Welch. If we were to do the inheritance method again we probably wouldn't pursue it since it was so much undoing of the parent that we could have just disregarded the parent and wrote a new class from scratch. 
- **Implementations:** Due to time constraints, we were not able to complete all the implementation blocks. This would be a next step for us to explore. For example, our `reestimate_emissions` and `reestimate_transitions` functions we did not have time to implement. We used CLaude to develop these two functions for us so that we could use them to test the rest of the code we wrote.

# Personal Reflections
## Yulia
This project was definitely a challenge for us to wrap our heads around. It was difficult trying to organize all the steps, organize the notebook, and initialize the MSA more so than implementing the forward, viterbi, and baum-welch which we had done before. After taking several meetings to understand initializing the MSA, columns, states, etc we were able to adapt from the pseudocode much better. Next steps would be to do more of the implementations, and spend more time training the model better for use in more accurate scoring with unaligned sequences.  

## Justin
I thought this was the hardest/biggest project of the course. I found it difficult to understand conceptually, but I was able to wrap my head around it after going over it in group meetings. It also took a lot more time coding than previous projects, as Viterbi, Forward, Backward, and Baum Welch all had to be rewritten to match the Profile HMM, which took a lot of time. Between the larger scope of this project and the limited time (during finals week) that we had to do it, I don't think we were able to fully complete the project in the way we would have liked. Still, this was a great learning experience and an enjoyable process.

## Maggie
This project was very challeneging in the beginning for all of us, but we had some really helpful synchronous meetings where we talked through the algoirithm and we each asked questions, and ultimately I think we were really able to get a good understanding of the algorithm. This was really helpful for us when we began trying to implement the code later on. Unfortunately, I had a bit of a family emergency pop up towards the end of the project, so I was not able to contribute as heavily to the coding and implementation as would have been ideal, but both of my group members were very understanding which I am very appreciative of. Next steps for us would be double checking our implementation, and hopefully testing it further with out chromosome 22 dataset that we have been using.

# Generative AI Appendix
Claude was used to revise pseudocode. 
Claude was used to develop our `reestimate_transitions` and `reestimate_emissions` functions to test our code. We did not have time to develop these functions ourselves. 
