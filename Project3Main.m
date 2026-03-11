% Project3Main.m
clear; clc;

%---- 0) Robot params (P1/P2) ----
params.L1=0.5; params.L2=0.3;
params.m1=2.0; params.m2=1.5;
params.m3=1.0; params.m4=0.5;
params.I1=eye(3)*0.01;
params.I2=eye(3)*0.005;
params.I4=eye(3)*0.002;
params.g=9.81;

%---- 1) Task-space waypoints & timing ----
poses = [0.6,0.0,0.2,pi/4;
         0.4,0.2,0.3,pi/6;
         0.5,0.1,0.25,pi/3]';
times = [0,2,4];
Ts    = 0.01;

%---- 2) Inverse kinematics ----
nPts = size(poses,2);
q_wp = zeros(4,nPts);
for k=1:nPts
  q_wp(:,k) = inverseKinematics(poses(:,k),params);
end
disp('Desired joint angles/displacements (q_wp):');
disp(q_wp);

%---- 2b) IK Verification via Forward Kinematics ----
ee_fk = zeros(3,nPts);
for k = 1:nPts
  th1 = q_wp(1,k); th2 = q_wp(2,k); d3v = q_wp(3,k);
  r   = (params.L1+params.L2)*cos(th2) + d3v;
  ee_fk(:,k) = [r*cos(th1); r*sin(th1); (params.L1+params.L2)*sin(th2)];
end
figure; hold on; grid on; axis equal;
plot3(poses(1,:), poses(2,:), poses(3,:), 'ro-', 'DisplayName','Desired Poses');
plot3(ee_fk(1,:),  ee_fk(2,:),  ee_fk(3,:),  'bx--','DisplayName','FK from IK');
title('IK Verification: Desired vs. Computed End‐Effector Positions');
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
legend('Location','best');

% Dynamics derivation & energie
[Mfun,Cfun,Gfun,Tfun,Vfun] = computeDynamics(params);
dq0 = zeros(4,1);
T0  = double( Tfun(q_wp(:,1), dq0) );
V0  = double( Vfun(q_wp(:,1)) );
M0  = double( Mfun(q_wp(:,1)) );
C0  = double( Cfun(q_wp(:,1), dq0) );
G0  = double( Gfun(q_wp(:,1)) );
disp('Kinetic energy T at wp1:');    disp(T0);
disp('Potential energy V at wp1:');  disp(V0);
disp('Inertia M at wp1:');           disp(M0);
disp('Coriolis C at wp1:');          disp(C0);
disp('Gravity G at wp1:');           disp(G0);

%Trajectory generation
[qtraj,dqtraj,ddqtraj,t] = generateTrajectory(q_wp,times,Ts);

% Controller gains 
gains.Kp = diag([100,100,50,50]);
gains.Kv = diag([20,20,10,10]);

%computed-torque
N = numel(t);
q   = zeros(4,N);
dq  = zeros(4,N);
tau = zeros(4,N);
q(:,1)  = qtraj(:,1);
dq(:,1) = dqtraj(:,1);

for k=1:N-1
  tau(:,k) = computedTorqueControl(...
    q(:,k), dq(:,k), ...
    qtraj(:,k), dqtraj(:,k), ddqtraj(:,k), ...
    Mfun, Cfun, Gfun, gains);
  Mnum = double(Mfun(q(:,k))) + 1e-6*eye(4);
  Cnum = double(Cfun(q(:,k),dq(:,k)));
  Gnum = double(Gfun(q(:,k)));
  dd    = Mnum \ (tau(:,k) - Cnum*dq(:,k) - Gnum);
  dq(:,k+1) = dq(:,k) + dd * Ts;
  q(:,k+1)  = q(:,k)  + dq(:,k) * Ts;
end
tau(:,end) = computedTorqueControl(...
  q(:,end), dq(:,end), ...
  qtraj(:,end), dqtraj(:,end), ddqtraj(:,end), ...
  Mfun, Cfun, Gfun, gains);

%Dynamic inversion mapping (Joint 2) 
q0  = q_wp(:,1);
dq0 = zeros(4,1);
acc = linspace(-10,10,50);
tau2 = zeros(size(acc));
for i = 1:numel(acc)
  ddqd = zeros(4,1); ddqd(2) = acc(i);
  tau_i = computedTorqueControl(...
    q0, dq0, q0, dq0, ddqd, ...
    Mfun, Cfun, Gfun, gains);
  tau2(i) = tau_i(2);
end
figure;
plot(acc, tau2, 'LineWidth',1.5);
xlabel('Desired Acceleration \ddot q_{d,2} (rad/s^2)');
ylabel('Torque \tau_2 (Nm)');
title('Dynamic Inversion Mapping for Joint 2');
grid on;

% Energy profiles
Ttraj = zeros(1,N);
Vtraj = zeros(1,N);
for i=1:N
  Ttraj(i) = double( Tfun(q(:,i), dq(:,i)) );
  Vtraj(i) = double( Vfun(q(:,i)) );
end
figure;
plot(t, Ttraj, 'b-', t, Vtraj, 'r--');
title('Energy Profiles');
xlabel('Time (s)'); ylabel('Energy (J)');
legend('Kinetic T','Potential V');
grid on;

%tracking error-
err = qtraj - q;
figure; hold on; grid on;
for i=1:4
  plot(t, err(i,:), 'DisplayName',['Joint ',num2str(i)]);
end
title('Joint Tracking Error');
xlabel('Time (s)'); ylabel('Error');
legend('Location','best');

%Trajectories & torques
plotResults(t, q, dq, ddqtraj, qtraj, dqtraj, ddqtraj, tau);



