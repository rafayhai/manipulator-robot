function plotResults(t,q,dq,ddq,qd,dqd,ddqd,tau)
nJ = size(q,1);
for i = 1:nJ
  figure;
  subplot(3,1,1);
    plot(t,qd(i,:),t,q(i,:));
    title(['Joint ',num2str(i),' Position']);
    xlabel('Time (s)'); ylabel('Angle/Disp');
    legend('q_d','q'); grid on;
  subplot(3,1,2);
    plot(t,dqd(i,:),t,dq(i,:));
    title('Velocity');
    xlabel('Time (s)'); ylabel('Vel'); legend('dq_d','dq'); grid on;
  subplot(3,1,3);
    plot(t,ddqd(i,:),t,ddq(i,:));
    title('Acceleration');
    xlabel('Time (s)'); ylabel('Acc'); legend('ddq_d','ddq'); grid on;
end

figure;
plot(t,tau');
title('Control Torques');
xlabel('Time (s)'); ylabel('Torque');
legend(arrayfun(@(i) ['\tau_',num2str(i)],1:nJ,'UniformOutput',false));
grid on;
end
