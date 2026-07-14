  close all
  clear all

  Iterations=50;
  timeStep=0.025; % division of time unit
  numTimeUnits = 40.0; % milliseconds  
  tspan=[0:timeStep:numTimeUnits];
  opts = odeset('AbsTol', 1e-8);

  DIM = 10;
  %Initial conditions vector
  x0=zeros(DIM,1);
  x0(1)=0.10;
  x0(2)=0.10;
  x0(3)=0.00;
  x0(4)=0.00;
  x0(5)=0.05*pi;
  x0(6)=0.00;
  x0(7)=0.10;
  x0(8)=0.00;
  x0(9)=0.10;
  x0(10)=0.00;

  Q_parameter_vf = 1.2;
  adduction = 0.05;
  p = GetStandardParameters(Q_parameter_vf,adduction);
  t0 = 0;
  tspan=[t0:timeStep:t0+20*numTimeUnits];
  [t,y]=ode23(@VentricularNeubauer,tspan,x0,opts,DIM,p); 
  x0 = y(end,:);
  t0 = t(end);
  tspan=[t0:timeStep:t0+2*numTimeUnits];
  [t,y]=ode23(@VentricularNeubauer,tspan,x0,opts,DIM,p);

  GlottalFlow=[];
  area_vm  = [];
  area_vf  = [];
  area_fvf = [];
  zeit = [];
  for i=1:1:size(t,1),
    theta_a = p.theta_0 + y(i,0+5);
    a_1 = p.a_01 + p.length * 2 * y(i,0+1);
    a_2 = p.a_02 + p.length * 2 * y(i,0+3);
    a_vm = a_2 - p.length * 2 * p.d_03 * sin(theta_a);
    a_4 = p.a_04 + p.length * 2 * y(i,0+7);
    a_5 = p.a_05 + p.length * 2 * y(i,0+9);
    d_3 = p.d_03;
    a_vf  = min(a_1, a_2);
    a_fvf = min(a_4, a_5);
    a_min = min(a_vf, a_vm);
    a_min = min(a_fvf, a_vm);
    gflow = sqrt(2.0*p.P_s/p.rho)*a_min*Theta(a_min);
    GlottalFlow=[GlottalFlow gflow];
    if a_vm<0,
      a_vm=0;
    end
    if a_vf<0,
      a_vf=0;
    end
    if a_fvf<0,
      a_fvf=0;
    end
    area_vm  = [area_vm a_vm];
    area_vf  = [area_vf a_vf];
    area_fvf = [area_fvf a_fvf];
    zeit=[zeit t(i)];
  end

  starttime=zeit(1);
  zeit=zeit-starttime;
  figure(1)
  p1=plot(zeit,area_vf,'b--');
  hold on
  p2=plot(zeit,area_vm,'r-');
  p3=plot(zeit,area_fvf,'g-');
%  xlim([0 20])
%  xticks([0:20:200])
%  ylim([0.0 0.3])
%  yticks([0:0.1:0.5])
  legend([p1 p2 p3],...
  {'Vocal Fold','Vocal Membrane','Ventricular Fold'},...
  'Location','northeast')
  legend('boxoff')
  xlabel('Time [ms]','FontSize',21)
  ylabel('Opening Area [cm^2]','FontSize',21)
  xlim([0.0 50.0])
  xticks([0.0:10.0:200])      
  ylim([0.0 0.30])
  yticks([0.0:0.1:10])
  set(gca, 'FontName', 'Times New Roman', 'FontSize', 21)
  drawnow
  

