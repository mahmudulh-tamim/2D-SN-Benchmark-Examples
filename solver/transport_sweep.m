function [phi,leak] = transport_sweep(mesh,total,source,angles,trace)
% Sweep cells on one diagonal together. All their upwind neighbours
% belong to the previous diagonal. Boundary face values start at zero.
[ny,nx] = size(total);
phi = zeros(ny,nx); leak = 0;
for sx = [-1 1]
    for sy = [-1 1]
        selected = angles(:,1)*sx>0 & angles(:,2)*sy>0;
        mu = abs(angles(selected,1))'; eta = abs(angles(selected,2))';
        w = angles(selected,3);
        ax = 2*mu/mesh.dx; ay = 2*eta/mesh.dy;
        xFace = zeros(ny,numel(w));
        yFace = zeros(nx,numel(w));
        for diagonal = 2:nx+ny
            i = (max(1,diagonal-ny):min(nx,diagonal-1))';
            j = diagonal-i;
            if sx<0, i = nx+1-i; end
            if sy<0, j = ny+1-j; end
            cellId = (i-1)*ny+j;
            inX = xFace(j,:); inY = yFace(i,:);
            % Diamond difference closes both face balances with one mean.
            Q = reshape(source(cellId),[],1);
            sigma = reshape(total(cellId),[],1);
            avg = (Q+ax.*inX+ay.*inY)./(sigma+ax+ay);
            xFace(j,:) = 2*avg-inX;
            yFace(i,:) = 2*avg-inY;
            phi(cellId) = reshape(phi(cellId),[],1)+avg*w;
            if trace && diagonal==2
                fprintf('cell %d Q %.5g mu %.5g eta %.5g inX %.5g outX %.5g\n', ...
                    cellId(1),Q(1),sx*mu(1),sy*eta(1),inX(1),xFace(j(1),1));
            end
        end
        leak = leak+(mesh.dy*sum(xFace,1).*mu+mesh.dx*sum(yFace,1).*eta)*w;
    end
end
end
