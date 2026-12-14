function r = solve_sn(mesh,p)
% One energy group with vacuum on the four edges.
angles = level_symmetric(p.order);
assert(isequal(size(p.total),size(p.scatter),size(p.nuF),[numel(mesh.y),numel(mesh.x)]));
assert(all(p.total(:)>=p.scatter(:)) && all(p.scatter(:)>=0));
assert(p.maxOuter>=1 && p.maxInner>=1 && p.tol>0 && p.absTol>0);
phi = ones(size(p.total))*p.initial; k = 1;
area = mesh.dx*mesh.dy;
r.converged = false; r.reason = 'outer iteration limit'; r.sweeps = 0;
for outer = 1:p.maxOuter
    old = phi; oldK = k;
    if p.eigen, fixed = p.nuF.*old/k; else, fixed = p.external; end
    for inner = 1:p.maxInner
        prev = phi;
        [phi,leak] = transport_sweep(mesh,p.total,fixed+p.scatter.*prev,angles,p.trace);
        assert(all(isfinite(phi(:))),'Nonfinite angular integral.');
        r.sweeps = r.sweeps+1;
        done = settled(phi,prev,p);
        if done || (p.eigen && p.singleSweep), break; end
    end
    if ~done && ~(p.eigen && p.singleSweep)
        r.reason = 'source iteration limit'; break
    end
    if ~p.eigen, r.converged = true; r.reason = 'fixed source'; break; end
    [k,scale] = power_update(k,old,phi,area*p.nuF);
    phi = phi*scale; leak = leak*scale;
    if p.verbose, fprintf('%5d k %.10g\n',outer,k); end
    if settled(k,oldK,p) && settled(phi,old,p)
        r.converged = true; r.reason = 'eigenvalue and field'; break
    end
end
if p.eigen, fixed = p.nuF.*phi/k; else, k = []; end
r.balance = area*sum(fixed(:)-(p.total(:)-p.scatter(:)).*phi(:))-leak;
r.k = k; r.phi = phi; r.leakage = leak; r.iterations = outer;
end

function ok = settled(a,b,p)
ok = max(abs(a(:)-b(:)))<=p.absTol+p.tol*max(abs(a(:)));
end
