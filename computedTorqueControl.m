function tau = computedTorqueControl(q,dq,qd,dqd,ddqd,Mfun,Cfun,Gfun,gains)
% τ = M(q)[ddqd+Kv(dqd−dq)+Kp(qd−q)] + C(q,dq)dq + G(q)
M = double( Mfun(q) );
C = double( Cfun(q,dq) );
G = double( Gfun(q) );
tau = M*(ddqd + gains.Kv*(dqd-dq) + gains.Kp*(qd-q)) + C*dq + G;
end
