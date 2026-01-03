       % matlab file for your plot ( remove c and use it in matlab)
       close all
       clear all
       load s1.p;
       load s2.p
       load s3.p
       load s4.p
       plot(s1(:,1),s1(:,2),'b','linewidth',2);
       hold;
       plot(s2(:,1),s2(:,2),'r *','linewidth',2);
       plot(s3(:,1),s3(:,2),'g-.','linewidth',2); 
       plot(s4(:,1),s4(:,2),'k-.','linewidth',2);
%        
       axis tight
       title(' Scattering TM wave by a Conducting Elliptic Cylinder')
       xlabel('\Phi angle')
       h= ylabel('$$\sqrt{\frac{\sigma}{\lambda}}$$')
       set(h,'Interpreter','latex','fontsize',10)
       legend('Series', 'MoM','PO','FDTD',4)
        gtext('\phi_0=90^o;   f=1[GHz]')
        gtext('A=\lambda;  B=\lambda/4 ')    
       print -djpeg -r300 ELMTM.jpg
       pause(5)   
       close all
