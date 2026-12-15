# BINF6250 PROJECT 11


`read_msa`:
open the fasta file
make an empty list for names and an empty list for sequences
for each line in the file:
    skip the line if it is empty
    if the line starts with ">", save the name and start a new empty sequence
    otherwise, add the line to the end of the current sequence
check that every sequence has the same length as the first one
if any sequence is a different length, stop with an error
give back the names and the sequences

`columns_classify`:
count how many sequences there are
count how many columns there are
start a match counter at 0
make an empty list for column labels
for each column:
    count how many sequences have a gap in this column
    divide by the number of sequences to get the gap fraction
    if the gap fraction is below the threshold:
        add 1 to the match counter
        label this column as a match state with that number (M1, M2, ..)
    otherwise:
        label this column as an insert state with the current match counter (I0, I1, ..)
L is the final value of the match counter
give back the column labels and L


`build_states`:
start the list with M0 (Begin) and I0
for each column number from 1 to L:
    add M, I and D for that column
add M(L+1) at the end (End)
give back the list

`build_allowed_transitions`:
make an empty dictionary
for each column number from 0 to L:
    the states in this column are M and I (and D, unless it is column 0)
    the next states are M of the next column and I of this column
    also add D of the next column, unless this is the last column
    give every state in this column that same list of next states
End gets an empty list, because nothing comes after End
give back the dictionary


`Label_Sequence`:
start the path with (M0, no residue)
for each column, look at the residue and the column label:
    match column + residue  - add (M_k, residue)
    match column + gap      - add (D_k, no residue)
    insert column + residue - add (I_k, residue)
    insert column + gap     - add nothing
end the path with (M(L+1), no residue)
give back the path

`estimate_emissions`:
for each match state, start every amino acid count at 0
for each path, for each (state, residue) where the state is a match state:
    add 1 to that residue's count for that state
for each match state:
    probability = (count + b) / (total residues in that state + 20 × b)

for the background, count every residue in every sequence (gaps skipped)
background probability = (count + b) / (total residues + 20 × b)
give every insert state (I0 to IL) that same background
leave delete states, Begin and End out

`estimate_transitions`:
for each path, for each pair of neighbouring states:
    add 1 to the count for (state to next state)
for each state:
    for each allowed next state (from section 2):
        weight = count + alpha
    probability = weight / sum of the weights for this state
give back the table

build_init:
M0 gets 1, every other state gets 0





function read_msa(file_path):
    names = []
    seqs = []
    for line in file:
        line = line.strip()
        if line == "":
            continue
        if line starts with ">":
            names.append(line[1:])
            seqs.append("")
        else:
            seqs[-1] = seqs[-1] + line        # handles sequences split over many lines

    aligned_length = len(seqs[0])
    for seq in seqs:
        if len(seq) != aligned_length:
            raise ValueError("sequences are not the same aligned length")
    return names, seqs


function classify_columns(seqs, gap_threshold = 0.5):
    num_seqs = len(seqs)
    num_columns = len(seqs[0])
    match_count = 0
    column_labels = []

    for col in range(num_columns):
        gaps = number of seqs where seq[col] == "-"
        gap_fraction = gaps / num_seqs

        if gap_fraction < gap_threshold:
            match_count = match_count + 1
            column_labels.append("M" + str(match_count))
        else:
            column_labels.append("I" + str(match_count))   # belongs to the insert after the last match

    L = match_count
    return column_labels, L


function build_states(L):
    states = ["M0", "I0"]                       # Begin and the leading insert
    for i in range(1, L + 1):
        states += [f"M{i}", f"I{i}", f"D{i}"]
    states.append(f"M{L+1}")                    # End
    return states


function build_allowed_transitions(L):
    allowed = {}
    for i in range(0, L + 1):
        column_states = [f"M{i}", f"I{i}"]
        if i >= 1:                              # there is no D0
            column_states.append(f"D{i}")

        next_states = [f"M{i+1}", f"I{i}"]
        if i < L:                               # there is no D after the last column
            next_states.append(f"D{i+1}")

        for state in column_states:
            allowed[state] = list(next_states)  # list() makes a separate copy for each state

    allowed[f"M{L+1}"] = []                     # End goes nowhere
    return allowed

    def label_sequence(seq, column_labels, L):
    path = [("M0", None)]
    for residue, label in zip(seq, column_labels):
        k = label[1:]                               # the number part, like "2"
        if label.startswith("M"):
            if residue == "-":
                path.append((f"D{k}", None))        # gap in a match column = delete
            else:
                path.append((label, residue))
        else:
            if residue != "-":
                path.append((label, residue))       # gaps in insert columns are skipped
    path.append((f"M{L+1}", None))
    return path


def estimate_emissions(paths, seqs, L, alphabet, b=1):
    emit = {}
    for i in range(1, L + 1):
        counts = {a: 0 for a in alphabet}
        for path in paths:
            for state, residue in path:
                if state == f"M{i}":
                    counts[residue] += 1
        total = sum(counts.values())
        emit[f"M{i}"] = {a: (counts[a] + b) / (total + len(alphabet) * b) for a in alphabet}

    bg_counts = {a: 0 for a in alphabet}
    for seq in seqs:
        for residue in seq:
            if residue != "-":
                bg_counts[residue] += 1
    bg_total = sum(bg_counts.values())
    background = {a: (bg_counts[a] + b) / (bg_total + len(alphabet) * b) for a in alphabet}

    for i in range(0, L + 1):
        emit[f"I{i}"] = dict(background)            # every insert state shares the background
    return emit


def estimate_transitions(paths, allowed, alpha=1):
    counts = {}
    for path in paths:
        states = [state for state, residue in path]
        for current, nxt in zip(states, states[1:]):
            counts[(current, nxt)] = counts.get((current, nxt), 0) + 1

    trans = {}
    for state, next_states in allowed.items():
        weights = {n: counts.get((state, n), 0) + alpha for n in next_states}
        total = sum(weights.values())
        trans[state] = {n: w / total for n, w in weights.items()}
    return trans


def build_init(states):
    return {s: (1.0 if s == "M0" else 0.0) for s in states}