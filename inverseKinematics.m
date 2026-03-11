function q = inverseKinematics(pose,params)
x = pose(1); y = pose(2); z = pose(3); phi = pose(4);
L1 = params.L1; L2 = params.L2;
theta1 = atan2(y,x);
r      = sqrt(x^2 + y^2);
theta2 = asin(z/(L1+L2));
d3     = r - (L1+L2)*cos(theta2);
theta4 = phi - (theta1 + theta2);
q = [theta1; theta2; d3; theta4];
end
