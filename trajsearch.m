% clc, clear

addpath("J2000PlanetaryModel/")
load("J200.mat")

% ok... we don't know how long the full journey will take.
% start on first available date, and generate all the 
% trajectories that go from earth to Jupiter (direct, we're 
% starting with the flyby and working backwards...) for
% varying flight times.
% Question: what would be good limits on the flight times?
% A Hohmann transfer would make sense as a baseline, but
% faster and slower transfers are possible. Maybe do +/-50%?
% For each flight time, note the departure C3 and arrival.
% We also need to calculate the maximum turning angle around
% earth at some point.


earth = 3;
jptr = 5;
rearth = r_earth()+500;

flybyindex = 1; % loop would go here
startday = J2000(earth).T(flybyindex);
% units are in AU
rearthflyby = J2000(earth).r(flybyindex,:);
rperiHohmann = mag(rearthflyby);
% need to find apoapsis somewhere...
% since this is just an estimate, can probably get away
% with using semi-major axis.
rapoHohmann = J2000(jptr).a;
semitransferHohmann = (rperiHohmann + rapoHohmann)/2;
t_hohmann = pi*sqrt(semitransferHohmann^3/1); % L7 S9, TU
mintimeTransfer = t_hohmann*0.5;
maxtimeTransfer = t_hohmann*1.5; % TODO not sure if these limits are sensical
vearthatflyby = J2000(earth).v(flybyindex,:);

% find jupiter position
transfers = [];
for deltattransfer=TUtoDays(mintimeTransfer):TUtoDays(maxtimeTransfer)
    % search on a day-to-day basis
    jptrarriveindex = find(J2000(jptr).T==round(startday+deltattransfer));
    rjptrarrive = J2000(jptr).r(jptrarriveindex,:);
    [vearthflybyout,vjptrarrive] = GaussToF(rearthflyby,rjptrarrive,deltattransfer);
    % stop calculating if this doesn't make sense
    if ~(all(isreal(vearthflybyout)) && all(isreal(vjptrarrive))); break; end
    vinfjptrarrive = vjptrarrive - J2000(jptr).v(jptrarriveindex,:); % TODO might not need to calc this here?
    vinfearthflyout = vearthflybyout - vearthatflyby; % sc must hit earth w/ this velocity
    
    % figure out earth flyby extrema
    rpmax = rearth; % technically min, but produces max delta
    vpmax = sqrt(mag(vinfearthflyout)^2 + 2*mu_earth()/rpmax);
    eccmax = (rpmax*vpmax)^2/mu_earth()/rpmax - 1; % eccentricity for max del w/o hitting earth
    del = 2*asin(1/eccmax);

    % Rodrigues Rotation Formula https://math.stackexchange.com/questions/142821/matrix-for-rotation-around-a-vector
    normal = cross(vinfearthflyout, vearthatflyby);
    normal = normal/mag(normal);
    W = [0, -normal(3), normal(2); normal(3), 0, -normal(1); -normal(2), normal(1), 0];
    rotmax = eye(3) + sin(del)*W + 2*sin(del/2)^2*W^2;
    rotmin = eye(3);

    vinfscflyinlow = (rotmin\vinfearthflyout')'
    vinfscflyinhigh = (rotmax\vinfearthflyout')'
    nvflyby = 10;
    for vindex = 0:nvflyby
        % search set number of equally spaced velocity vectors
        vinfscflyin = vinfscflyinhigh*(vindex/10) + vinfscflyinlow*(1-vindex/nvflyby)
        vearthflybyin = vinfscflyin + vearthatflyby % find heliocentric velocity
        % don't know: earth depart time, earth depart velocity, DSM time,
        % DSM velocity
        % actually, ideal path to vearthflybyin is pretty independent of
        % the exact dates.
        % dsm time drives dsm position and post-dsm vel
        % launch time drives 
        fprintf("");
    end
end