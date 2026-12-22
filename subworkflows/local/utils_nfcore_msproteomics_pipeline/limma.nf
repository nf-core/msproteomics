// Validate the whole design before fitting any comparison. One observation per subject and condition.
def limmaDesign(rows, reference, contrasts) {
    def runs = rows.collect { it[0] }
    if (runs.any { it.bioreplicate == null }) {
        error('--diann_limma requires an explicit bioreplicate (subject ID) on every row')
    }
    if (runs.groupBy { it.sample }.any { sample, group -> group.size() > 1 }) {
        error('--diann_limma requires one run per sample. Fractions and repeated injections are unsupported.')
    }
    def groups = runs.groupBy { it.condition }
    def names = groups.keySet().sort()
    if (names.size() < 2 || groups.values().any { it.size() < 2 }) {
        error('--diann_limma requires at least two conditions and two biological replicates per condition')
    }
    def subjects = names.collect { name ->
        def ids = groups[name].collect { it.bioreplicate }.toSet()
        if (ids.size() != groups[name].size()) {
            error("--diann_limma: more than one run per subject in condition '${name}'")
        }
        ids
    }
    def paired = subjects.every { it == subjects[0] }
    if (!paired && runs.collect { it.bioreplicate }.toSet().size() != runs.size()) {
        error('--diann_limma requires either complete pairing across conditions or disjoint subject IDs')
    }

    // Enumerate only known condition pairs. Condition names never enter an R expression.
    def pairs = names.collectMany { target ->
        names.findAll { it != target }.collect { ref -> [target: target, reference: ref] }
    }
    if (contrasts == 'pairwise') {
        if (reference && !names.contains(reference)) {
            error("--diann_limma: unknown --ref_condition '${reference}'")
        }
        pairs = pairs.findAll { pair ->
            reference ? pair.reference == reference : pair.target < pair.reference
        }
    } else {
        if (reference) {
            error('--diann_limma: use either --ref_condition or explicit --contrasts')
        }
        pairs = contrasts.split(';', -1).collect { item ->
            def term = item.trim()
            def matches = pairs.findAll { pair ->
                term == "${pair.target}-${pair.reference}" || term == "${pair.target} - ${pair.reference}"
            }
            if (matches.size() != 1 || names.contains(term)) {
                error("--diann_limma: '${term}' must be an unambiguous target-reference comparison")
            }
            matches[0]
        }
        if (pairs.toSet().size() != pairs.size()) {
            error('--diann_limma: duplicate comparisons in --contrasts')
        }
    }

    def comparisons = []
    pairs.eachWithIndex { pair, index ->
        comparisons << pair + [id: String.format('comparison_%03d', index + 1), paired: paired]
    }
    return [formula: paired ? '~ treatment + subject' : '~ treatment', comparisons: comparisons]
}
