%% ME-351 Project II - P2 : Planar (2-D) truss FEM program
%  Bar element formulation, direct stiffness assembly, elimination method.
%  Run as a script (needs MATLAB R2016b or later because of local functions).
%  caseID = 1 : four-bar truss, Chandrupatla & Belegundu, Ch.3 (US units)
%  caseID = 2 : 3-bar triangular truss, hand-checkable by method of joints (SI)
clear; clc; close all;

caseID = 1;

%% ------------------------- INPUT DATA -------------------------------
switch caseID
    case 1      % units: lb, in, psi
        coord = [  0  0;      % node 1  (x, y)
                  40  0;      % node 2
                  40 30;      % node 3
                   0 30];     % node 4
        conn  = [1 2;         % element connectivity (node i, node j)
                 3 2;
                 1 3;
                 4 3];
        E     = 29.5e6 * ones(4,1);    % Young's modulus per element
        A     = 1.0    * ones(4,1);    % cross-section area per element
        F     = zeros(2*size(coord,1),1);
        F(2*2-1) = 20000;              % 20000 lb in +x at node 2
        fixed = [1 2 7 8];             % u1 v1 u4 v4 = 0 (global DOF numbers)
        unitF = 'lb'; unitL = 'in'; unitS = 'psi';
    case 2      % units: N, m, Pa
        coord = [0 0; 4 0; 2 3];
        conn  = [1 2; 1 3; 2 3];
        E     = 200e9 * ones(3,1);
        A     = 1e-3  * ones(3,1);
        F     = zeros(6,1);
        F(2*3) = -10000;               % 10 kN downward at node 3
        fixed = [1 2 4];               % pin at node 1, roller at node 2 (v2=0)
        unitF = 'N'; unitL = 'm'; unitS = 'Pa';
end

nn   = size(coord,1);       % number of nodes
ne   = size(conn,1);        % number of elements
ndof = 2*nn;

%% --------------- ASSEMBLE GLOBAL STIFFNESS MATRIX --------------------
K  = zeros(ndof);
Le = zeros(ne,1); cs = zeros(ne,2);
for e = 1:ne
    i = conn(e,1);  j = conn(e,2);
    dx = coord(j,1) - coord(i,1);
    dy = coord(j,2) - coord(i,2);
    L  = hypot(dx,dy);
    c  = dx/L;  s = dy/L;
    Le(e) = L;  cs(e,:) = [c s];
    ke = E(e)*A(e)/L * [ c*c  c*s -c*c -c*s;
                         c*s  s*s -c*s -s*s;
                        -c*c -c*s  c*c  c*s;
                        -c*s -s*s  c*s  s*s];
    dof = [2*i-1 2*i 2*j-1 2*j];
    K(dof,dof) = K(dof,dof) + ke;
end

%% --------------- BOUNDARY CONDITIONS & SOLUTION ----------------------
free = setdiff(1:ndof, fixed);
Q = zeros(ndof,1);
Q(free) = K(free,free) \ F(free);       % nodal displacements
R = K*Q - F;                            % reactions (nonzero at fixed DOFs only)

%% --------------- ELEMENT AXIAL FORCE, STRAIN, STRESS ------------------
strain = zeros(ne,1); stress = zeros(ne,1); force = zeros(ne,1);
for e = 1:ne
    i = conn(e,1);  j = conn(e,2);
    c = cs(e,1);    s = cs(e,2);
    qe = Q([2*i-1 2*i 2*j-1 2*j]);
    strain(e) = (1/Le(e)) * [-c -s c s] * qe;
    stress(e) = E(e)*strain(e);
    force(e)  = stress(e)*A(e);
end

%% ----------------------------- OUTPUT ---------------------------------
fprintf('\n=== NODAL DISPLACEMENTS (%s) ===\n', unitL);
fprintf('Node        u            v\n');
for n = 1:nn
    fprintf('%3d   %12.6f %12.6f\n', n, Q(2*n-1), Q(2*n));
end
fprintf('\n=== SUPPORT REACTIONS (%s) ===\n', unitF);
for d = fixed
    fprintf('DOF %2d (node %d, %s):  %12.4f\n', d, ceil(d/2), ...
            char('u'+(mod(d,2)==0)*('v'-'u')), R(d));
end
fprintf('\n=== ELEMENT RESULTS ===\n');
fprintf('Elem  Nodes   Length      Strain          Stress (%s)     Axial force (%s)\n', unitS, unitF);
for e = 1:ne
    fprintf('%3d   %d-%d  %9.4f  %12.4e  %14.4f  %14.4f\n', e, ...
            conn(e,1), conn(e,2), Le(e), strain(e), stress(e), force(e));
end
fprintf('\nEquilibrium check  sum(Fx) = %.3e ,  sum(Fy) = %.3e\n', ...
        sum(R(1:2:end)) + sum(F(1:2:end)), ...
        sum(R(2:2:end)) + sum(F(2:2:end)));

%% ----------------- PLOTS (green and yellow shades) --------------------
cGold   = [0.85 0.65 0.00];    % undeformed shape  (yellow)
cDkGrn  = [0.00 0.40 0.15];    % deformed shape    (green)
cLtGrn  = [0.60 0.85 0.35];    % tension colour end of the map
cYel    = [1.00 0.90 0.30];    % compression colour end of the map

% scale factor so the deformation is visible
span  = max(max(coord)) - min(min(coord));
umax  = max(abs(Q));
sf    = 0.15*span/max(umax,eps);

figure('Color','w','Name','Truss: undeformed vs deformed');
hold on; axis equal; grid on; box on;
for e = 1:ne
    p = coord(conn(e,:),:);
    pd = p + sf*[Q(2*conn(e,1)-1) Q(2*conn(e,1)); Q(2*conn(e,2)-1) Q(2*conn(e,2))];
    h1 = plot(p(:,1),  p(:,2),  '-',  'Color',cGold,  'LineWidth',3);
    h2 = plot(pd(:,1), pd(:,2), '--', 'Color',cDkGrn, 'LineWidth',2.5);
end
plot(coord(:,1),coord(:,2),'o','MarkerFaceColor',cYel,'MarkerEdgeColor',cDkGrn,'MarkerSize',9);
for n = 1:nn
    text(coord(n,1),coord(n,2),sprintf('  %d',n),'Color',cDkGrn,'FontWeight','bold');
end
legend([h1 h2],{'Undeformed',sprintf('Deformed (x%.0f)',sf)},'Location','best');
xlabel(['x (' unitL ')']); ylabel(['y (' unitL ')']);
title('Planar truss - undeformed and deformed shape');

figure('Color','w','Name','Truss: element stress');
hold on; axis equal; grid on; box on;
smax = max(abs(stress)); if smax==0, smax = 1; end
for e = 1:ne
    p = coord(conn(e,:),:);
    t = (stress(e)/smax + 1)/2;                 % 0 = compression, 1 = tension
    col = (1-t)*cYel + t*cDkGrn;                % yellow -> green
    plot(p(:,1),p(:,2),'-','Color',col,'LineWidth',5);
    mid = mean(p,1);
    text(mid(1),mid(2),sprintf('%.3g',stress(e)),'BackgroundColor','w', ...
         'EdgeColor',col,'HorizontalAlignment','center');
end
plot(coord(:,1),coord(:,2),'o','MarkerFaceColor',cYel,'MarkerEdgeColor',cDkGrn,'MarkerSize',8);
xlabel(['x (' unitL ')']); ylabel(['y (' unitL ')']);
title(['Element stress (' unitS '):  yellow = compression, green = tension']);