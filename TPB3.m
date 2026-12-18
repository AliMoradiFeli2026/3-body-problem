clear
clc

rr12 = 384400;
m_e = 5.974e21;
m_m = 7.348e19;
mu = m_m/(m_e + m_m);
mu_e = 398600.4418;

tspan = [0 100];

z0 = [20000/rr12 0 0 0 4.464242354532289/1.022 0];

options =  odeset('RelTol',1e-7);
[t,z] = ode45(@ort_ode,tspan,z0,options);

figure(1)

plot3(z(:,1),z(:,3),z(:,5))
hold on
plot3(-mu,0,0,'r*',1-mu,0,0,'b*')

figure(2)

plot(t,z(:,1))
xlabel('Time (s)');
ylabel('X (m)');
title('time-space diagram ');

figure(3)
plot(t,z(:,3))
xlabel('Time (s)');
ylabel('Y (m)');
title('time-space diagram ');

function dzdt = ort_ode(t,z)
m_e = 5974e21;
m_m = 7348e19;
mu = m_m/(m_e + m_m);
dzdt = zeros(6,1);
r1 = sqrt((z(1)+mu)^2 + z(3)^2 + z(5)^2);
r2 = sqrt((z(1)-(1-mu))^2 + z(3)^2 + z(5)^2);
dzdt(1) = z(2);
dzdt(2) = z(1) + 2*z(4) - ((1-mu)/r1^3)*(z(1)+mu) + (mu/r2^3)*(z(1)-(1-mu));
dzdt(3) = z(4);
dzdt(4) = z(3)-2*z(2)-((1-mu)/r1^3)*z(3) - (mu/r2^3)*z(3);
dzdt(5) = z(6);
dzdt(6) = -((1-mu)/r1^3)*z(5) - (mu/r2^3)*z(5);
end