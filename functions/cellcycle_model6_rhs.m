function dy = cellcycle_model6_rhs(~,x,u)
Vsa = 3.08012306936376;
Vsb = 72.0363716605484;
Vsd = 6.683e9;
Vse = 9.63880455125085;
Vsp = 3.11473481123000;
kda = 5.92359484334629;
kdb = 0.00918684371761979;
kdd = 1.96196872844034;
kdd1 = 24.8644919378555;
kde = 3.39410180513638;
kpi = 0.122557796911775;
kpii = 1.39950363633483;
kpiii = 0.346822491126608;
kx = 0.0798344924062738;
if nargin == 0
    dy = struct('Vsa',Vsa,'Vsb',Vsb,'Vsd',Vsd,'Vse',Vse,'Vsp',Vsp,'kda',kda,'kdb',kdb, ...
        'kdd',kdd,'kdd1',kdd1,'kde',kde,'kpi',kpi,'kpii',kpii,'kpiii',kpiii,'kx',kx);
    return
end
if isfield(u,'pars')
    [Vsa,Vsb,Vsd,Vse,Vsp,kda,kdb,kdd,kdd1,kde,kpi,kpii,kpiii,kx] = deal( ...
        u.pars.Vsa,u.pars.Vsb,u.pars.Vsd,u.pars.Vse,u.pars.Vsp,u.pars.kda,u.pars.kdb, ...
        u.pars.kdd,u.pars.kdd1,u.pars.kde,u.pars.kpi,u.pars.kpii,u.pars.kpiii,u.pars.kx);
end
p21 = x(1);
Cd = x(2);
E2F = x(3);
Ce = x(4);
Ca = x(5);
Cb = x(6);
palboEffect = 1-u.palbo./(1+max(u.ICp,realmin));
signal = (u.noco*max(u.SN,realmin)/u.cfg.nocoK).^u.cfg.nocoHill;
nocoEffect = u.cfg.nocoEmin+(1-u.cfg.nocoEmin)./(1+signal);
dy = zeros(6,1);
dy(1) = Vsp*E2F - Vsp*Cb/(Cb+kx)*p21*nocoEffect;
dy(2) = Vsd*u.GF*E2F - Vsd*(Cd/(kdd+Cd));
dy(3) = (1-E2F)*(kpiii/(kpiii+Cb))*((Cd/(kdd1+Cd))*palboEffect+Ce*(kpi/(kpi+p21)))-E2F*Ca*(kpii/(kpii+p21));
dy(4) = Vse*E2F-Vse*(Ce/(kde+Ce))*Ca*(kpii/(kpii+p21));
dy(5) = Vsa*E2F-Vsa*(Ca/(kda+Ca));
dy(6) = Vsb*Ca*(kpii/(kpii+p21))-Vsb*(Cb/(kdb+Cb));
if isfield(u,'pars') && isfield(u.pars,'tscale')
    dy = u.pars.tscale*dy;
end
end
