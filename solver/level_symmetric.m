function angles = level_symmetric(order)
% Positive quadrant of the projected level-symmetric rule.
% Each weight includes the two opposite out-of-plane directions.
switch order
    case 2
        levels = 1/sqrt(3); weights = 1; index = 1;
    case 16
        levels = [.138956875067780345 .392289261444811712 ...
                  .537096561300879080 .650426450628771771 ...
                  .746750573614681065 .831996556910044145 ...
                  .909285500943725292 .980500879011739882];
        weights = [.048987239158038534 .041329597869844023 ...
                   .020303200739365208 .026550075781349845 ...
                   .037907440795600400 .013529504778675634 ...
                   .032636937202685070 .010376957838539909];
        index = [1 2 3 4 4 3 2 1, 2 5 6 7 6 5 2, 3 6 8 8 6 3, ...
                 4 7 8 7 4, 4 6 6 4, 3 5 3, 2 2, 1];
    otherwise
        error('Only S2 and S16 tables are supplied.');
end
m = numel(levels);
assert(numel(index)==m*(m+1)/2);
positive = zeros(numel(index),3);
k = 0;
for j = 1:m
    for i = 1:m+1-j
        k = k+1;
        positive(k,:) = [levels(i),levels(j),weights(index(k))/4];
    end
end
angles = [positive;positive.*[-1 1 1];positive.*[1 -1 1];positive.*[-1 -1 1]];
assert(abs(sum(angles(:,3))-1)<1e-12);
end
