function run_tests()
addpath(fullfile(fileparts(mfilename('fullpath')),'..','solver'));
for order = [2 16]
    A = level_symmetric(order);
    assert(size(A,1)==order*(order+2)/2);
    assert(max(abs(A(:,1:2)'*A(:,3)))<1e-14);
    assert(max(abs((A(:,1:2).^2)'*A(:,3)-1/3))<1e-13);
end
mesh = rect_mesh(2,1,2,1);
p.total = 1; p.scatter = 0; p.external = 2; p.nuF = 0;
p.order = 2; p.eigen = false; p.singleSweep = false; p.initial = 0;
p.tol = 1e-9; p.absTol = 1e-11; p.maxInner = 100; p.maxOuter = 100;
p.trace = false; p.verbose = false;
r = solve_sn(mesh,p);
assert(r.converged && abs(r.phi-2/(1+3/sqrt(3)))<1e-12);
assert(abs(r.balance)<1e-12);
mesh = rect_mesh(2,1,.25,.2); p.order = 16;
p.total = ones(5,8); p.scatter = .4*p.total; p.nuF = 0*p.total;
p.external = reshape(1:40,5,8);
a = solve_sn(mesh,p); p.external = fliplr(p.external);
b = solve_sn(mesh,p);
assert(a.converged && b.converged && abs(a.balance)<1e-7);
assert(max(max(abs(a.phi-fliplr(b.phi))))<1e-10);
p.maxInner = 1;
r = solve_sn(mesh,p); assert(~r.converged);
fprintf('2D discrete ordinates checks passed.\n');
end
