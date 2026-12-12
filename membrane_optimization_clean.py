import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

                                                                          
feed_flow      = 100.0                             
feed_fraction     = 0.40                                                       
selectivity  = 30.0                                        
permeate_pressure = 1.0                                
temperature      = 298.0                      
gas_constant  = 8.314               
compressor_efficiency  = 0.75                              
hours_per_year  = 8000.0                               
electricity_cost = 0.08                                                               
membrane_cost  = 45.0                                                                           
permeance   = 7.0e-4                                                        
driving_force_factor     = 0.50                                                   
purity_exponent  = 0.75                                                          
min_purity  = 0.76                                          
min_recovery= 0.72                                  
variable_bounds = np.array([[2000.0, 20000.0],          
                   [5.0,    35.0],              
                   [0.15,   0.60]])               

                                                                          
def y0_local(xf, alpha, phi):
    a = phi - alpha*phi
    b = (1-xf-phi) + alpha*phi + alpha*xf
    c = -alpha*xf
    if abs(a) < 1e-12:
        return -c/b
    disc = max(b*b - 4*a*c, 0.0)
    roots = [(-b+np.sqrt(disc))/(2*a), (-b-np.sqrt(disc))/(2*a)]
    valid = [r for r in roots if xf < r < 1.0]
    return valid[0] if valid else float(np.clip(roots[0], xf, 0.999))

def evaluate(x, alpha=selectivity, exponent=purity_exponent, df=driving_force_factor):
    A, P, theta = [float(v) for v in x]
    phi = permeate_pressure / P
    y0 = y0_local(feed_fraction, alpha, phi)
    y = feed_fraction + (y0 - feed_fraction) * (1.0 - theta)**exponent                              
    recovery = theta * y / feed_fraction                                              
    xr = (feed_fraction - theta*y) / max(1.0-theta, 1e-9)                             
    J_avg = permeance * (P - permeate_pressure) * df                                        
    A_req = (theta * feed_flow) / max(J_avg, 1e-12)                            
    W_kW = feed_flow * gas_constant * temperature * np.log(P / permeate_pressure) / compressor_efficiency / 1000.0
    C_comp = W_kW * hours_per_year * electricity_cost                          
    C_mem  = membrane_cost * A                                      
    C_tot  = C_comp + C_mem
    permeate_kmol_yr = theta * feed_flow * 3600.0 * hours_per_year / 1000.0
    spec_cost = C_tot / permeate_kmol_yr                             
    spec_cost_A = C_tot / (permeate_kmol_yr * y)                               
    return dict(A=A, P=P, theta=theta, purity=y, recovery=recovery,
                retentate=xr, A_req=A_req, W_kW=W_kW, C_comp=C_comp,
                C_mem=C_mem, C_tot=C_tot, spec_cost=spec_cost,
                spec_cost_A=spec_cost_A)

def violations(x, **params):
    e = evaluate(x, **params)
    return [max(0.0, min_purity - e['purity']),
            max(0.0, min_recovery - e['recovery']),
            max(0.0, e['A_req'] - e['A']) / 1000.0,                         
            max(0.0, e['recovery'] - 0.99),
            max(0.0, -e['retentate'])]

def penalised(x, r=500.0):
    e = evaluate(x); v = violations(x)
    return e['spec_cost'] + r * sum(vi*vi for vi in v) + 10.0 * sum(v)

def is_feasible(x, tol=1e-9):
    return all(v <= tol for v in violations(x))

def repair(x, target_purity=0.7602):
    A, P, theta = [float(v) for v in x]
    if evaluate([A, P, theta])['purity'] < target_purity:
        lo_t, hi_t = 0.15, theta                                           
        for _ in range(80):
            mid = 0.5*(lo_t+hi_t)
            if evaluate([A, P, mid])['purity'] >= target_purity: lo_t = mid
            else: hi_t = mid
        theta = lo_t
    A = max(A, evaluate([A, P, theta])['A_req'])
    return np.array([A, P, theta])

                                                                          
def run_ga(pop_size=60, gens=120, seed=42, pc=0.85, pm=0.08):
    rng = np.random.default_rng(seed)
    lo, hi = variable_bounds[:,0], variable_bounds[:,1]
    pop = lo + (hi-lo) * rng.random((pop_size, 3))
    hist, t0 = [], time.time()
    best, best_cost = None, np.inf                                          
    for g in range(gens):
        fit = np.array([penalised(ind) for ind in pop])
        for ind in pop:                                      
            if is_feasible(ind):
                c = evaluate(ind)['spec_cost']
                if c < best_cost: best_cost, best = c, ind.copy()
        hist.append(best_cost if best is not None else np.nan)               
        idx = np.argsort(fit)
        new_pop = [pop[idx[0]].copy(), pop[idx[1]].copy()]                
        def tournament():
            cand = rng.integers(0, pop_size, 3)
            return pop[cand[np.argmin(fit[cand])]].copy()
        while len(new_pop) < pop_size:
            p1, p2 = tournament(), tournament()
            child = p1.copy()
            if rng.random() < pc:
                w = rng.random(3); child = w*p1 + (1-w)*p2
            if rng.random() < pm:
                child = child + rng.normal(0, 0.07, 3) * (hi-lo)
            new_pop.append(np.clip(child, lo, hi))
        pop = np.array(new_pop)
    for ind in pop:
        if is_feasible(ind):
            cost = evaluate(ind)['spec_cost']
            if cost < best_cost:
                best_cost, best = cost, ind.copy()
    if best is None:                                                     
        best = pop[np.argmin([penalised(ind) for ind in pop])]
    return best, evaluate(best)['spec_cost'], hist, time.time()-t0, gens*pop_size

                                                                          
def run_pso(swarm=50, iters=120, seed=42, c1=1.8, c2=1.8):
    rng = np.random.default_rng(seed)
    lo, hi = variable_bounds[:,0], variable_bounds[:,1]
    pos = lo + (hi-lo) * rng.random((swarm, 3))
    vel = rng.normal(0, 0.05, (swarm, 3)) * (hi-lo)
    pbest = pos.copy()
    pbest_fit = np.array([penalised(p) for p in pos])
    gbest = pbest[np.argmin(pbest_fit)].copy(); gbest_fit = pbest_fit.min()
    hist, t0 = [], time.time()
    best, best_cost = None, np.inf                                          
    vmax = 0.20 * (hi-lo)
    for it in range(iters):
        for p in pos:
            if is_feasible(p):
                c = evaluate(p)['spec_cost']
                if c < best_cost: best_cost, best = c, p.copy()
        hist.append(best_cost if best is not None else np.nan)               
        w = 0.9 - 0.5 * it / iters
        r1, r2 = rng.random((swarm,3)), rng.random((swarm,3))
        vel = w*vel + c1*r1*(pbest-pos) + c2*r2*(gbest-pos)
        vel = np.clip(vel, -vmax, vmax)
        pos = np.clip(pos + vel, lo, hi)
        fit = np.array([penalised(p) for p in pos])
        better = fit < pbest_fit
        pbest[better], pbest_fit[better] = pos[better], fit[better]
        if pbest_fit.min() < gbest_fit:
            gbest_fit = pbest_fit.min(); gbest = pbest[np.argmin(pbest_fit)].copy()
    for particle in pos:
        if is_feasible(particle):
            cost = evaluate(particle)['spec_cost']
            if cost < best_cost:
                best_cost, best = cost, particle.copy()
    if best is None:
        best = gbest
    return best, evaluate(best)['spec_cost'], hist, time.time()-t0, iters*swarm

                                                                          
def bfgs_minimize(f, z0, maxiter=120, tol=1e-5):
    n = len(z0); count = [0]
    def feed_flow(z):
        count[0] += 1; return f(z)
    def grad(z):
        g = np.zeros(n); eps = 1e-6
        for i in range(n):
            zp = z.copy(); zp[i] += eps
            zm = z.copy(); zm[i] -= eps
            g[i] = (feed_flow(zp) - feed_flow(zm)) / (2*eps)
        return g
    z = np.array(z0, dtype=float); Hinv = np.eye(n)
    gz = grad(z); fz = feed_flow(z)
    for _ in range(maxiter):
        if np.linalg.norm(gz) < tol: break
        p = -Hinv @ gz
        if gz @ p >= 0:                                                  
            Hinv = np.eye(n); p = -gz
        step, ok = 1.0, False                                               
        while step > 1e-7:
            zn = z + step*p; fn = feed_flow(zn)
            if fn <= fz + 1e-4 * step * (gz @ p): ok = True; break
            step *= 0.5
        if not ok: break
        gn = grad(zn); s = zn - z; yk = gn - gz; sy = float(s @ yk)
        if abs(fn - fz) < 1e-10:                                              
            z, gz, fz = zn, gn, fn; break
        if sy > 1e-12:                                                 
            rho = 1.0/sy
            I = np.eye(n)
            Hinv = (I - rho*np.outer(s, yk)) @ Hinv @ (I - rho*np.outer(yk, s)) \
                   + rho*np.outer(s, s)
        z, gz, fz = zn, gn, fn
    return z, count[0]

bfgs_stages = []
def run_penalty_bfgs(z0=(0.35, 0.50, 0.45), params=None, do_repair=True):
    params = params or {}
    lo, hi = variable_bounds[:,0], variable_bounds[:,1]
    def to_x(z): return lo + np.clip(z, 0.0, 1.0) * (hi-lo)
    def obj_z(z, r):
        x = to_x(z); e = evaluate(x, **params); v = violations(x, **params)
        pen = r * sum(vi*vi for vi in v)
        exc = [max(0.0,-zi) + max(0.0, zi-1.0) for zi in z]
        bnd = 50.0 * sum(ei*ei for ei in exc) + 5.0 * sum(exc)
        return e['spec_cost'] + pen + bnd
    z = np.array(z0, dtype=float)
    hist, t0, n_eval = [], time.time(), 0
    stages = []
    for r in [1.0, 10.0, 100.0, 1000.0, 5000.0]:
        z, nf = bfgs_minimize(lambda zz: obj_z(zz, r), z)
        n_eval += nf
        x = to_x(z); e = evaluate(x, **params)
        stages.append(dict(r=r, spec_cost=e['spec_cost'],
                           violation=sum(violations(x, **params)),
                           penalised=float(obj_z(z, r)), x=x.tolist(),
                           purity=e['purity'], recovery=e['recovery']))
        hist.append(e['spec_cost'])
    x = to_x(z)
    if do_repair and not params:
        x = repair(x)                                                        
    bfgs_stages.clear(); bfgs_stages.extend(stages)
    return x, penalised(x) if not params else evaluate(x, **params)['spec_cost'], \
           hist, time.time()-t0, n_eval

                                                                          

def show_assumptions():
    print("\nMODEL ASSUMPTIONS")
    print(f"Feed flow: {feed_flow:.1f} mol/s; feed fraction of gas A: {feed_fraction:.2f}")
    print(f"Selectivity: {selectivity:.1f}; temperature: {temperature:.1f} K")
    print(f"Permeance: {permeance:.2e} mol/m2/s/bar; driving-force factor: {driving_force_factor:.2f}")
    print(f"Compressor efficiency: {compressor_efficiency:.2f}; annual operation: {hours_per_year:.0f} h")
    print(f"Electricity: ${electricity_cost:.2f}/kWh; annual membrane cost: ${membrane_cost:.2f}/m2")
    print(f"Minimum purity: {min_purity:.2f}; minimum recovery: {min_recovery:.2f}")
    print("Feed flow, feed composition, selectivity, permeance and cost factors are fixed inputs.")
    print("Optimised variables: membrane area, feed pressure and stage cut.")

if __name__ == "__main__":
    show_assumptions()
    results = {}
    for name, fn in [("GA", run_ga), ("PSO", run_pso), ("Penalty-BFGS", run_penalty_bfgs)]:
        x, fit, hist, elapsed, neval = fn()
        e = evaluate(x)
        assert is_feasible(x), f"{name} result is not strictly feasible!"
        results[name] = dict(x=x.tolist(), fit=float(fit),
                             hist=[None if np.isnan(h) else float(h) for h in hist],
                             elapsed=float(elapsed), n_eval=int(neval), eval=e)
        if name == "GA":
            print("   Search: 120 generations x 60 candidates = 7,200 evaluations")
        elif name == "PSO":
            print("   Search: 120 iterations x 50 particles = 6,000 evaluations")
        else:
            print(f"   Search: 5 penalty stages; {neval} function evaluations")
        print(f"\n{name}: A={e['A']:.0f} m2  P={e['P']:.2f} bar  theta={e['theta']:.4f}")
        print(f"   purity={e['purity']:.4f}  recovery={e['recovery']:.4f}  A_req={e['A_req']:.0f} m2")
        print(f"   W={e['W_kW']:.0f} kW  C_mem=${e['C_mem']:,.0f}/yr  C_comp=${e['C_comp']:,.0f}/yr")
        print(f"   SPECIFIC COST = ${e['spec_cost']:.4f}/kmol permeate "
              f"(${e['spec_cost_A']:.4f}/kmol of A)  evals={neval}  time={elapsed:.2f}s")
    results["Penalty-BFGS"]["stages"] = [dict(s) for s in bfgs_stages]                                          
    e_bf = evaluate(results["Penalty-BFGS"]["x"])
    results["Penalty-BFGS"]["repaired"] = e_bf

                                                                    
    seeds = [1, 3, 7, 11, 42, 99, 123, 555, 2024, 2026]
    robust = {}
    for nm, fn in [("GA", run_ga), ("PSO", run_pso)]:
        costs = []
        for s in seeds:
            if s == 42:
                costs.append(results[nm]["eval"]["spec_cost"]); continue
            xx, *_ = fn(seed=s); costs.append(evaluate(xx)["spec_cost"])
        robust[nm] = dict(costs=costs, mean=float(np.mean(costs)),
                          std=float(np.std(costs)), best=float(min(costs)),
                          worst=float(max(costs)))
        print(f"{nm} 10 seeds: mean={np.mean(costs):.4f} std={np.std(costs):.4f} "
              f"best={min(costs):.4f} worst={max(costs):.4f}")
    starts = [(0.35,0.50,0.45), (0.05,0.05,0.05), (0.9,0.9,0.9),
              (0.5,0.2,0.8), (0.1,0.85,0.3)]
    bf_costs = []
    for st in starts:
        if st == starts[0]:
            bf_costs.append(results["Penalty-BFGS"]["eval"]["spec_cost"]); continue
        xx, *_ = run_penalty_bfgs(z0=st); bf_costs.append(evaluate(xx)["spec_cost"])
    robust["Penalty-BFGS"] = dict(costs=bf_costs, mean=float(np.mean(bf_costs)),
                                  std=float(np.std(bf_costs)), best=float(min(bf_costs)),
                                  worst=float(max(bf_costs)))
    print(f"BFGS 5 starts: costs = {[round(c,4) for c in bf_costs]}")
    results["robustness"] = robust

                                                          
    scenarios = [("Base case", {}),
                 ("Selectivity alpha = 25", dict(alpha=25.0)),
                 ("Selectivity alpha = 35", dict(alpha=35.0)),
                 ("Purity exponent = 0.65", dict(exponent=0.65)),
                 ("Purity exponent = 0.85", dict(exponent=0.85)),
                 ("Driving-force factor = 0.40", dict(df=0.40)),
                 ("Driving-force factor = 0.60", dict(df=0.60))]
    sens = []
    for label, prm in scenarios:
        if not prm:
            e_s = results["Penalty-BFGS"]["eval"]
        else:
            xx, *_ = run_penalty_bfgs(params=prm, do_repair=False)
                                                      
            xx = np.array(xx, dtype=float)
            for _ in range(200):
                if evaluate(xx, **prm)['purity'] >= 0.7602: break
                xx[2] -= 0.0005
            xx[0] = max(xx[0], evaluate(xx, **prm)['A_req'])
            e_s = evaluate(xx, **prm)
        sens.append(dict(label=label, A=e_s['A'], P=e_s['P'], theta=e_s['theta'],
                         purity=e_s['purity'], recovery=e_s['recovery'],
                         spec_cost=e_s['spec_cost']))
        print(f"Sensitivity [{label}]: cost={e_s['spec_cost']:.4f} P={e_s['P']:.1f} theta={e_s['theta']:.3f}")
    results["sensitivity"] = sens

                                                                      
    sweep = []
    P_opt = results["Penalty-BFGS"]["eval"]["P"]
    for th in [0.20, 0.30, 0.37, 0.40, 0.43, 0.50]:
        e_req = evaluate([10000, P_opt, th])
        e_s = evaluate([e_req['A_req'], P_opt, th])
        sweep.append(dict(theta=th, purity=e_s['purity'], recovery=e_s['recovery'],
                          A_req=e_s['A_req'], spec_cost=e_s['spec_cost'],
                          feasible=bool(e_s['purity'] >= min_purity and e_s['recovery'] >= min_recovery)))
    results["theta_sweep"] = sweep
    with open("results.json", "w") as f: json.dump(results, f, indent=2)

                                
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw=dict(width_ratios=[3, 2]))
    for name in ["GA", "PSO"]:
        h = np.array([np.nan if v is None else v for v in results[name]['hist']], dtype=float)
        ax[0].plot(np.arange(1, len(h)+1), h, lw=1.8, label=name)
    ax[0].set_xlabel("Generation (GA) / Iteration (PSO)")
    ax[0].set_ylabel("Best feasible specific cost so far ($/kmol)")
    ax[0].set_title("(a) GA and PSO convergence (cumulative best)"); ax[0].grid(alpha=0.3); ax[0].legend()
    stages = results["Penalty-BFGS"]["stages"]
    ax[1].plot([s['r'] for s in stages], [s['spec_cost'] for s in stages], 'o-', lw=1.8, color="green")
    ax[1].set_xscale("log"); ax[1].set_xlabel("Penalty parameter, r")
    ax[1].set_ylabel("Specific cost ($/kmol)", color="green")
    ax2 = ax[1].twinx()
    ax2.plot([s['r'] for s in stages], [s['violation'] for s in stages], 's--', lw=1.5, color="darkred")
    ax2.set_ylabel("Total constraint violation", color="darkred")
    ax[1].set_title("(b) Penalty-BFGS: outer (SUMT) stages"); ax[1].grid(alpha=0.3)
    plt.tight_layout(); plt.savefig("convergence.png", dpi=200); plt.close()

                               
    thetas = np.linspace(0.15, 0.50, 60)
    ys, rs = [], []
    for th in thetas:
        e = evaluate([10000, P_opt, th]); ys.append(e['purity']); rs.append(e['recovery'])
    fig, ax = plt.subplots(1,2, figsize=(10,4))
    ax[0].plot(thetas, ys, lw=2, label="Purity"); ax[0].plot(thetas, rs, lw=2, label="Recovery")
    ax[0].axhline(min_purity, ls="--", c="gray", label="Min. purity / recovery")
    ax[0].axhline(min_recovery, ls="--", c="gray")
    ax[0].axvspan(0.37, 0.43, color="green", alpha=0.10)
    ax[0].set_xlabel("Stage cut, theta"); ax[0].set_ylabel("Purity / Recovery (-)")
    ax[0].set_title(f"Purity-Recovery trade-off at P = {P_opt:.1f} bar", fontsize=10)
    ax[0].grid(alpha=0.3); ax[0].legend(fontsize=8)
    Ps = np.linspace(5, 35, 60); costs = []
    th_fixed = results["Penalty-BFGS"]["eval"]["theta"]
    for P in Ps:
        e_req = evaluate([10000, P, th_fixed])
        costs.append(evaluate([e_req['A_req'], P, th_fixed])['spec_cost'])
    ax[1].plot(Ps, costs, lw=2, color="darkred")
    ax[1].set_xlabel("Feed pressure (bar)"); ax[1].set_ylabel("Specific cost ($/kmol)")
    ax[1].set_title("Cost vs pressure (A = A_req, theta fixed)", fontsize=10)
    ax[1].grid(alpha=0.3)
    plt.tight_layout(); plt.savefig("tradeoff.png", dpi=200); plt.close()
    print("\nSaved results.json, convergence.png, tradeoff.png")
