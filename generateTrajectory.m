function [qtraj,dqtraj,ddqtraj,t] = generateTrajectory(q_wp,t_wp,Ts)
[nJ,nW] = size(q_wp);
t        = t_wp(1):Ts:t_wp(end);
nT       = numel(t);
qtraj    = zeros(nJ,nT);
dqtraj   = zeros(nJ,nT);
ddqtraj  = zeros(nJ,nT);
for i = 1:nJ
  for k = 1:(nW-1)
    t0 = t_wp(k); tf = t_wp(k+1);
    Q  = [1,t0,  t0^2,   t0^3;
          0,1,   2*t0,   3*t0^2;
          1,tf,  tf^2,   tf^3;
          0,1,   2*tf,   3*tf^2];
    b  = [q_wp(i,k); 0; q_wp(i,k+1); 0];
    a  = Q\b;
    idx = (t>=t0 & t<=tf);
    tt  = t(idx);
    qtraj(i,idx)   = a(1) + a(2)*tt + a(3)*tt.^2 + a(4)*tt.^3;
    dqtraj(i,idx)  =      a(2) + 2*a(3)*tt + 3*a(4)*tt.^2;
    ddqtraj(i,idx) =           2*a(3) + 6*a(4)*tt;
  end
end
end
