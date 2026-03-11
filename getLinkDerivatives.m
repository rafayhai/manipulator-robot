function [Jv,Jw,pcom] = getLinkDerivatives(qs,params)
q1 = qs(1); q2 = qs(2); d3 = qs(3); q4 = qs(4);
L1 = params.L1; L2 = params.L2;
% Joint axes
w1 = [0;0;1];
w2 = [sin(q1); -cos(q1); 0];
w3 = [0;0;0];
w4 = w2;
% COM positions
pcom{1} = [(L1/2)*cos(q1)*cos(q2);
           (L1/2)*sin(q1)*cos(q2);
           (L1/2)*sin(q2)];
pcom{2} = [(L1*cos(q2)+(L2/2)*cos(q2))*cos(q1);
           (L1*cos(q2)+(L2/2)*cos(q2))*sin(q1);
           L1*sin(q2)+(L2/2)*sin(q2)];
pcom{3} = [(L1+L2)*cos(q2)*cos(q1)+(d3/2)*cos(q1);
           (L1+L2)*cos(q2)*sin(q1)+(d3/2)*sin(q1);
           (L1+L2)*sin(q2)];
pcom{4} = [(L1+L2)*cos(q2)*cos(q1)+d3*cos(q1);
           (L1+L2)*cos(q2)*sin(q1)+d3*sin(q1);
           (L1+L2)*sin(q2)];
% Jacobians
for i = 1:4
  Jw{i} = [w1, w2, w3, w4];
  Jv{i} = [cross(w1,pcom{i}), ...
           cross(w2,pcom{i}), ...
           [cos(q1)*cos(q2); sin(q1)*cos(q2); sin(q2)], ...
           cross(w4,pcom{i})];
end
end
