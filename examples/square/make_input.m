function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(4,4,0.05,0.05);
[x,y] = meshgrid(mesh.x,mesh.y);
material = ones(size(x));
total = 1; scatter = .7; production = .39;
mesh.material = material;
p.total = total(material); p.scatter = scatter(material); p.nuF = production(material);
p.order = 16; p.eigen = true; p.initial = 1; p.singleSweep = true;
p.maxOuter = 3000; p.maxInner = 3000;
p.tol = 1e-7; p.absTol = 1e-10; p.trace = false; p.verbose = false;
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
