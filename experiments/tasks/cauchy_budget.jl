# Last paragraph of the nonconvex experiments (synthetic n = 2000, c = 1, Cauchy loss, construction (b)):
# blocks with first- and second-order models, block 0 only and FS-BB for 300 s from 3 starting points
# (maxiter = 1e8, max_fevals = 1e9). The runs end by the time limit, so the counts depend on the machine.
cauchy_budget_tasks(; protocol=default_protocol()) =
    [mktask("cauchy_budget|$model", (kind=:synthetic, n=2000, c=1.0, construction=:b, loss=:cauchy, model=model), k, m;
            protocol, maxiter=100_000_000, max_fevals=1_000_000_000, time_limit=300.0)
     for (m, model) in (("blocks", :linear), ("blocks", :hess), ("block0", :linear), ("fsbb", :linear)) for k in 1:3]
tasks() = cauchy_budget_tasks()
