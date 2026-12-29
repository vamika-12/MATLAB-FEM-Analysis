%% ME-351 Project II - P1 : CST plane-strain plate (N = 125)
clear; clc; close all;

%% ---------- Colour palette (blue / purple / pink) ----------
cBg         = [0.96 0.94 1.00];   % soft lavender background
cBlueLight  = [0.80 0.88 1.00];
cBlue       = [0.25 0.45 0.90];
cPurple     = [0.58 0.33 0.82];
cPurpleDark = [0.35 0.15 0.60];
cPink       = [1.00 0.45 0.70];
cPinkLight  = [1.00 0.80 0.91];
cMagenta    = [0.80 0.20 0.60];
% custom colormap: blue -> purple -> pink
cmapBPP = interp1([0 0.5 1]', [cBlue; cPurple; cPink], linspace(0,1,256)');

%% ---------- Parameters ----------
N = 125;
a = mod(N,5);  b = mod(floor(N/5),5);  c = floor(N/25);
d = mod(N,3);  e = mod(floor(N/3),3);

W = 0.60 + 0.05*a;      % m
H = 0.40 + 0.05*b;      % m
E = 69e9;  nu = 0.32;  t = 0.010;      % Pa, -, m
P = (40 + 5*c)*1e3;     % N

nx = 2 + d;  ny = 1 + e;               % divisions
nNodes = (nx+1)*(ny+1);
nElem  = 2*nx*ny;
ndof   = 2*nNodes;

%% ---------- Nodes (row by row from bottom-left) ----------
dx = W/nx;  dy = H/ny;
coords = zeros(nNodes,2);
for j = 1:ny+1
    for i = 1:nx+1
        n = (j-1)*(nx+1) + i;
        coords(n,:) = [(i-1)*dx, (j-1)*dy];
    end
end

%% ---------- Connectivity (anticlockwise) ----------
conn = zeros(nElem,3);  k = 0;
for j = 1:ny
    for i = 1:nx
        n1 = (j-1)*(nx+1)+i;   % bottom-left
        n2 = n1 + 1;           % bottom-right
        n4 = n1 + (nx+1);      % top-left
        n3 = n4 + 1;           % top-right
        if mod(N,2)==0         % even: bottom-left -> top-right diagonal
            k=k+1; conn(k,:) = [n1 n2 n3];
            k=k+1; conn(k,:) = [n1 n3 n4];
        else                   % odd: other diagonal (top-left -> bottom-right)
            k=k+1; conn(k,:) = [n1 n2 n4];
            k=k+1; conn(k,:) = [n2 n3 n4];
        end
    end
end

%% ---------- Boundary conditions: left edge (x=0) fixed ----------
fixedNodes = find(abs(coords(:,1)) < 1e-12);
fixedDOF = sort([2*fixedNodes-1; 2*fixedNodes]);
allDOF = (1:ndof)';
freeDOF = setdiff(allDOF, fixedDOF);

%% ---------- Load vector ----------
F = zeros(ndof,1);
rightNodes = find(abs(coords(:,1) - W) < 1e-12);   % bottom to top
if mod(c,2)==0
    % c even: point load at top-right node
    topRight = nNodes;
    F(2*topRight-1) = P;
else
    % c odd: uniform traction -> consistent nodal loads
    for m = 1:length(rightNodes)
        if m==1 || m==length(rightNodes)
            F(2*rightNodes(m)-1) = P/(2*ny);   % end nodes: half share
        else
            F(2*rightNodes(m)-1) = P/ny;       % interior nodes
        end
    end
end

%% ---------- Print mesh info ----------
fprintf('N=%d: a=%d b=%d c=%d d=%d e=%d\n',N,a,b,c,d,e);
fprintf('W=%.3f m, H=%.3f m, P=%.1f kN\n',W,H,P/1e3);
fprintf('nx=%d, ny=%d, nodes=%d, elements=%d, total DOF=%d, free DOF=%d\n\n',...
        nx,ny,nNodes,nElem,ndof,numel(freeDOF));

disp('Nodal coordinates (m) and DOF numbering:');
T1 = table((1:nNodes)', coords(:,1), coords(:,2), 2*(1:nNodes)'-1, 2*(1:nNodes)', ...
    'VariableNames',{'Node','x','y','DOF_u','DOF_v'});
disp(T1);
disp('Connectivity table:');
T2 = table((1:nElem)', conn(:,1), conn(:,2), conn(:,3), ...
    'VariableNames',{'Elem','n1','n2','n3'});
disp(T2);

%% ---------- Plot mesh ----------
figure('Name','Mesh','Color',cBg); hold on; axis equal; box on;
set(gca,'Color',[1 1 1],'XColor',cPurpleDark,'YColor',cPurpleDark);
for el = 1:nElem
    xy = coords(conn(el,:),:);
    % alternate light blue / light pink so adjacent triangles stand out
    if mod(el,2)==1, fc = cBlueLight; else, fc = cPinkLight; end
    patch(xy(:,1),xy(:,2),fc,'EdgeColor',cPurple,'LineWidth',1.2);
    cen = mean(xy,1);
    text(cen(1),cen(2),sprintf('E%d',el),'Color',cMagenta,'FontSize',8,...
        'FontWeight','bold','HorizontalAlignment','center');
end
for n = 1:nNodes
    plot(coords(n,1),coords(n,2),'o','MarkerEdgeColor',cPurpleDark,...
        'MarkerFaceColor',cPurple,'MarkerSize',5);
    text(coords(n,1)+0.008,coords(n,2)+0.012,...
        sprintf('%d (%d,%d)',n,2*n-1,2*n),'FontSize',8,'Color',cPurpleDark);
end
plot(coords(fixedNodes,1),coords(fixedNodes,2),'s','MarkerSize',11,...
    'MarkerEdgeColor',cPink,'MarkerFaceColor','none','LineWidth',1.8);
title(sprintf('Mesh: node # (DOF u,v), E# = element;  nx=%d ny=%d nodes=%d elems=%d freeDOF=%d',...
    nx,ny,nNodes,nElem,numel(freeDOF)),'Color',cPurpleDark);
xlabel('x (m)'); ylabel('y (m)');

%% ---------- Plane strain D matrix ----------
D = E/((1+nu)*(1-2*nu)) * [1-nu, nu,   0;
                           nu,   1-nu, 0;
                           0,    0,    (1-2*nu)/2];

%% ---------- Element [B], [k], assembly ----------
K = zeros(ndof,ndof);
Ball = zeros(3,6,nElem);  Aall = zeros(nElem,1);
for el = 1:nElem
    nd = conn(el,:);
    x = coords(nd,1);  y = coords(nd,2);
    A = 0.5*det([1 x(1) y(1); 1 x(2) y(2); 1 x(3) y(3)]);
    bb = [y(2)-y(3), y(3)-y(1), y(1)-y(2)];
    cc = [x(3)-x(2), x(1)-x(3), x(2)-x(1)];
    B = (1/(2*A)) * [bb(1) 0 bb(2) 0 bb(3) 0;
                     0 cc(1) 0 cc(2) 0 cc(3);
                     cc(1) bb(1) cc(2) bb(2) cc(3) bb(3)];
    ke = t*A*(B'*D*B);
    dofs = [2*nd(1)-1 2*nd(1) 2*nd(2)-1 2*nd(2) 2*nd(3)-1 2*nd(3)];
    K(dofs,dofs) = K(dofs,dofs) + ke;
    Ball(:,:,el) = B;  Aall(el) = A;
    if el <= 2   % print first two as sample
        fprintf('--- Element %d: Area = %.6e m^2\n',el,A);
        disp('[B] ='); disp(B);
        disp('[k_e] (N/m) ='); disp(ke);
    end
end
disp('[D] (Pa) ='); disp(D);
fprintf('Global stiffness matrix K is %dx%d (symmetry err = %.2e)\n\n',...
        ndof,ndof,norm(K-K','fro'));

%% ---------- Solve by own Gauss elimination ----------
Kff = K(freeDOF,freeDOF);
Ff  = F(freeDOF);
uf  = gauss_solve(Kff,Ff);
U = zeros(ndof,1);  U(freeDOF) = uf;

disp('Nodal displacements (m):');
T3 = table((1:nNodes)', U(1:2:end), U(2:2:end), ...
    'VariableNames',{'Node','u_x','u_y'});
disp(T3);
fprintf('Check vs MATLAB backslash: max diff = %.3e\n', max(abs(uf - Kff\Ff)));

R = K*U - F;   % reactions at fixed DOFs
fprintf('Sum of horizontal reactions = %.2f N (applied load = %.2f N)\n\n',...
        sum(R(1:2:end)), sum(F(1:2:end)));

%% ---------- Strains and stresses ----------
eps_all = zeros(nElem,3); sig_all = zeros(nElem,3); sz = zeros(nElem,1);
vm = zeros(nElem,1);
for el = 1:nElem
    nd = conn(el,:);
    dofs = [2*nd(1)-1 2*nd(1) 2*nd(2)-1 2*nd(2) 2*nd(3)-1 2*nd(3)];
    eps_all(el,:) = (Ball(:,:,el)*U(dofs))';
    sig_all(el,:) = (D*eps_all(el,:)')';
    sz(el) = nu*(sig_all(el,1)+sig_all(el,2));      % plane strain sigma_z
    sx=sig_all(el,1); sy=sig_all(el,2); txy=sig_all(el,3);
    vm(el) = sqrt(0.5*((sx-sy)^2+(sy-sz(el))^2+(sz(el)-sx)^2)+3*txy^2);
end
disp('Element strains and stresses:');
T4 = table((1:nElem)', eps_all(:,1), eps_all(:,2), eps_all(:,3), ...
    sig_all(:,1)/1e6, sig_all(:,2)/1e6, sig_all(:,3)/1e6, vm/1e6, ...
    'VariableNames',{'Elem','eps_x','eps_y','gam_xy','sig_x_MPa','sig_y_MPa','tau_xy_MPa','vonMises_MPa'});
disp(T4);

%% ---------- Deformed shape ----------
figure('Name','Deformed','Color',cBg); hold on; axis equal; box on;
set(gca,'Color',[1 1 1],'XColor',cPurpleDark,'YColor',cPurpleDark);
scale = 0.1*max(W,H)/max(abs(U));
def = coords + scale*[U(1:2:end), U(2:2:end)];
for el = 1:nElem
    xy0 = coords(conn(el,:),:);  xy1 = def(conn(el,:),:);
    patch(xy0(:,1),xy0(:,2),'w','FaceColor','none','EdgeColor',cBlue,...
        'LineStyle','--','LineWidth',1);
    patch(xy1(:,1),xy1(:,2),cPink,'FaceAlpha',0.45,'EdgeColor',cPurple,'LineWidth',1.5);
end
title(sprintf('Deformed (pink/purple) vs undeformed (blue dashed), scale = %.0f',scale),...
    'Color',cPurpleDark);
xlabel('x (m)'); ylabel('y (m)');

%% ---------- Von Mises stress map (blue -> purple -> pink) ----------
figure('Name','Von Mises','Color',cBg); hold on; axis equal; box on;
set(gca,'Color',[1 1 1],'XColor',cPurpleDark,'YColor',cPurpleDark);
patch('Faces',conn,'Vertices',coords,'FaceVertexCData',vm/1e6,...
      'FaceColor','flat','EdgeColor',cPurpleDark,'LineWidth',1);
colormap(cmapBPP);
cb = colorbar; cb.Label.String = 'von Mises stress (MPa)';
cb.Color = cPurpleDark;
title('Element von Mises stress','Color',cPurpleDark);
xlabel('x (m)'); ylabel('y (m)');

%% ================= Local function: Gauss elimination =================
function x = gauss_solve(A,b)
    n = length(b);
    Ab = [A b];
    for k = 1:n-1
        [~,p] = max(abs(Ab(k:n,k)));  p = p+k-1;      % partial pivoting
        if p~=k, Ab([k p],:) = Ab([p k],:); end
        for i = k+1:n
            f = Ab(i,k)/Ab(k,k);
            Ab(i,k:end) = Ab(i,k:end) - f*Ab(k,k:end);
        end
    end
    x = zeros(n,1);
    for i = n:-1:1                                    % back substitution
        x(i) = (Ab(i,end) - Ab(i,i+1:n)*x(i+1:n))/Ab(i,i);
    end
end