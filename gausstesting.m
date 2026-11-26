r1 = [1 0 0];
r2 = [0 1 0];

dt = pi/2*0.8;
[v1s, v2s] = GaussToF(r1, r2, dt, true);
[v1l, v2l] = GaussToF(r1, r2, dt, false);


figure(1); clf;
plot3([],[],[]);
hold on
ax = gca;
plot3(r1(1), r1(2), r1(3), 'Marker', '.', 'MarkerSize', 20, 'Color', [0 0 0]);
plot3(r2(1), r2(2), r2(3), 'Marker', '.', 'MarkerSize', 20, 'Color', [0 1 0]);
plotorbit(ax, r1, v1s, dt, 100, "short", [1 0 0]);
plotorbit(ax, r1, v1l, dt, 100, "long", [0 0 1]);
axis equal

cross(r1, v1l)