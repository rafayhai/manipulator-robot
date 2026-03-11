function [Mfun,Cfun,Gfun,Tfun,Vfun] = computeDynamics(params)
% Builds numeric function handles for Lagrange terms

syms q1 q2 d3 q4 dq1 dq2 dd3 dq4 real
qs  = [q1; q2; d3; q4];
dqs = [dq1; dq2; dd3; dq4];

L1 = params.L1; L2 = params.L2;
m  = [params.m1,params.m2,params.m3,params.m4];
Icell = {params.I1, params.I2, zeros(3), params.I4};
g  = params.g;

% Jacobians & COMs
[Jv,Jw,pcom] = getLinkDerivatives(qs, params);

% Kinetic & potential energy
T = sym(0); V = sym(0);
for i = 1:4
  T = T + 0.5*m(i)*(dqs.'*Jv{i}.'*Jv{i}*dqs) ...
        + 0.5*(Jw{i}*dqs).' * Icell{i} * (Jw{i}*dqs);
  V = V + m(i)*g*pcom{i}(3);
end

% Inertia M
M = sym(zeros(4));
for i = 1:4
  for j = 1:4
    M(i,j) = diff(diff(T - V, dqs(i)), dqs(j));
  end
end

% Coriolis C
C = sym(zeros(4));
for k = 1:4
  for j = 1:4
    for i = 1:4
      term = diff(M(k,j),qs(i)) + diff(M(k,i),qs(j)) - diff(M(i,j),qs(k));
      C(k,j) = C(k,j) + 0.5*term*dqs(i);
    end
  end
end

% Gravity G
G = jacobian(V, qs).';

% Convert to numeric functions
Mfun = matlabFunction(M,  'Vars',{qs});
Cfun = matlabFunction(C,  'Vars',{qs,dqs});
Gfun = matlabFunction(G,  'Vars',{qs});
Tfun = matlabFunction(T,  'Vars',{qs,dqs});
Vfun = matlabFunction(V,  'Vars',{qs});
end

