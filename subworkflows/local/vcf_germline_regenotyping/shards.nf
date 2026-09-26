//
// Number of shards for the Re-genotyping target list (stage 3)
//
// The joint VCF depends very slightly on the shard count (HPC test, 2026-09-26: INFO/QD on 2 of 31,852 records with 21 versus
// 100 shards; no genotype or per-sample value differed, and the same shard count reproduces exactly), so treat it as part of
// the run's parameters: it is logged at start-up. The time of a shard grows with the number of intervals in it, so the
// default keeps the intervals per shard about constant instead of using a fixed number of shards.

def regenotypingShardCount( n_intervals, n_bases ) {
    // an explicit params.regenotyping.scatter_count always wins
    if ( params.regenotyping.scatter_count ) {
        return params.regenotyping.scatter_count as int
    }
    def wanted = Math.ceil( n_intervals / ( params.regenotyping.intervals_per_shard as double ) ) as int
    // never more shards than the cap, and never more than there are bases (SplitIntervals cannot cut finer)
    def cap = Math.min( params.regenotyping.max_scatter as long, n_bases as long ) as int
    return Math.min( Math.max( wanted, 1 ), cap )
}
