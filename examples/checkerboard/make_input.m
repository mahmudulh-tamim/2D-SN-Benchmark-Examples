function make_input()
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','..','solver'));
mesh = rect_mesh(24,24,0.2,0.2);
[x,y] = meshgrid(mesh.x,mesh.y);
% Material 1 occupies the lower left tile. Each tile is 4 cm wide.
material = 1+mod(floor(x/4)+floor(y/4),2);
total = [1;1]; scatter = [.7;.7]; production = [.24;.39];
mesh.material = material;
p.total = total(material); p.scatter = scatter(material); p.nuF = production(material);
p.order = 16; p.eigen = true; p.initial = 1; p.singleSweep = true;
p.maxOuter = 3000; p.maxInner = 3000;
p.tol = 1e-7; p.absTol = 1e-10; p.trace = false; p.verbose = false;
save(fullfile(here,'mesh.mat'),'mesh','-v7');
save(fullfile(here,'input.mat'),'p','-v7');
end
