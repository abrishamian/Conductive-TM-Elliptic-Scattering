C              .__________________________________________.
C              |           IN THE NAME OF GOD             |
C              |             M.S.Abrishamian              |
C              |   K.N. Toosi University of Technology    |
C              |               Tehran - Iran              |
C              |             P.O.Box 16315-1355           |
C              |      Email: msabrish@eetd.kntu.ac.ir     |
C              |__________________________________________|
c         *****************************************************************
c         *    SCATTERING OF EM WAVE BY A METALIC ELLIPTIC CYLINDER       *
c         *    METHOD = PO      (PHYSICAL OPTIC)                          *
c         *    POLARIZATION = TM                                          *
c         *                                                               *
c         *****************************************************************
C**************************************************************************
	PROGRAM POZCYLIN
	IMPLICIT NONE
	INTEGER MAX
	PARAMETER(MAX = 4000)
	REAL X(MAX),Y(MAX),PHI,DPH,RMN,W,DL(MAX),A,B,NORM(2)
	COMPLEX JC,CJS(MAX),CYBESRH0,EZ
	REAL PI,U0,LAMBDA,BETA,FR,R,C,RCS,PHI0,A1,B1,DC
	INTEGER NCELL,I,IP
	COMMON/AB/A,B
	EXTERNAL CYBESRH0
C--------------------------<< CONSTANTS >>------------------------------
	JC = (0.0,1.0)                 !  SQRT(-1)
	PI = 4.0 * ATAN(1.D0)          !  PI = 3.1415
	C = 2.997925E8                 !  SPEED OF LIGHT
	U0 = 1.256640E-6               !  E0 =PERMEABLITY OF FEEE SPACE
	FR = 1.E9                      !  FREQUENCY
	LAMBDA = C/FR                  !  WAVELENGTH
	BETA = 2.D0 * PI / LAMBDA      !  K = WAVE NUMBER
	W = 2*PI*FR
	A = LAMBDA
	B = LAMBDA/4
	PRINT*,' INTERFUCAL DISTANCE = BETA*F', SQRT(A*A-B*B)*BETA
	PRINT*,'A/LAMBDA  AND B/LAMBDA IN ELLIPTIC CYLINDER '
	PRINT*,'A/LAMBDA=',A/LAMBDA,'    B/LAMBDA=',B/LAMBDA
	DPH = 0.180
	PHI0 = PI/2
	CALL HELIPTIC(PHI0,A,B,DPH,X,Y,NCELL)
	CALL TEST(X,Y,NCELL)
	PRINT*,'NUMBER OF CELLS=',NCELL
	OPEN(UNIT= 1,FILE='s3.p')
C-----------------------------------------------------------------------
	DO I = 1 , NCELL-1
	 A1 = X(I)
	 B1 = X(I+1)
	 CALL QGAUS(A1,B1,DC)
	 DL(I) = ABS(DC)
	ENDDO
C------------------------------------------------------------------------
	DO I = 1 , NCELL
	  CALL NORMAL(I,A,B,X,Y,NORM)
	EZ = EXP(-JC*BETA*( X(I)*COS(PHI0) + Y(I)*SIN(PHI0) ) )
	  CJS(I) = -2.0*EZ*( NORM(1)*COS(PHI0) + NORM(2)*SIN(PHI0))/377.
	ENDDO
	R = 10*LAMBDA
	DO IP = PHI0 , 180+PHI0	 
	 EZ = (0.0,0.0)
	 PHI = IP*PI/180.
	 DO I = 1 , NCELL
	  RMN=BETA*SQRT((X(I)-R*COS(PHI+PHI0))**2 +
	&  (Y(I)-R*SIN(PHI+PHI0))**2)
	  EZ = EZ + CYBESRH0(RMN)*CJS(I)*W*U0*DL(I)/4.
	 ENDDO
	 RCS = (2*PI*R*CABS(EZ)**2/LAMBDA)
	 WRITE(*,41)REAL(IP-PHI0), sqrt( RCS)
	 WRITE(1,41)REAL(IP-PHI0), sqrt(RCS)
	ENDDO
 41   FORMAT(3X,F10.4,3X,F10.4)
	STOP
	END
C***********************************************************************
      SUBROUTINE NORMAL(I,A,B,X,Y,NORM)
	IMPLICIT NONE
	REAL A,B,C,X(*),Y(*),NORM(*)
	INTEGER I
	C = SQRT(B**4*X(I)*X(I) + A**4*Y(I)*Y(I))
	NORM(1) = B*B*X(I)/C
      NORM(2) = A*A*Y(I)/C
	RETURN
	END
C***********************************************************************
	SUBROUTINE HELIPTIC(PHI0,A,B,DPH,X,Y,L)
	IMPLICIT NONE
	REAL A,X(*),Y(*),DPH,PI,PHI,B,PHI0
	INTEGER N,L,I
	PI = ACOS(-1.)
	N = 180./DPH
	L = 0
	DO I =  1 , N-1 
	 L = L + 1
	 PHI = I*DPH*PI/180.
	 X(L) = A*COS(PHI+PHI0-PI/2)
	 Y(L) = B*SIN(PHI+PHI0-PI/2)
	ENDDO
	RETURN
	END
C***********************************************************************
      SUBROUTINE TEST(X,Y,L)
	IMPLICIT NONE
	REAL X(*),Y(*),R
	INTEGER I,J,L
	DO I = 1 , L
	 DO J = 1 , L
	  IF(I.NE.J)THEN
	   R = SQRT((X(I)-X(J))**2+(Y(I)-Y(J))**2)
	   IF(R.LT.1.E-8)THEN
		PRINT*,'SOMETHING WRONG !!!!!!!!!!!'
		STOP
	   ENDIF
	  ENDIF
	 ENDDO
	ENDDO
	PRINT*,' THERE IS NO MISTAKE ????'
	RETURN
	END
C***********************************************************************
	COMPLEX FUNCTION CYBESRH0(X)
	IMPLICIT  NONE
	REAL X,T,Y,SIG,BN,BK,BKP1,BKP2,TINY,JN,J1,J0
	REAL Y0,YN,YK,YKM1,YKM2,C(5),PI,GAMMA
	INTEGER M,MM,IU,N,K
	DATA C/17.1032, 0.2639, 0.6487, -0.0018, 0.6457/
	N = 0
	PI = ACOS(-1.D0)
	IU = ABS(X)
	M = INT( C(1)+C(2)*IU+C(3)*IU+C(4)*IU+C(5)*MAX(N,IU) )
	M = 4*INT(M/4)
	MM = M
	TINY = 3.D-35
	K = MM
	BKP1 = 0.0
	BK = TINY*M
	T = 2.D0*BK
	Y = 2.D0*BK/K
	SIG = 1.D0
	DO K = MM-1,0,-1
	   BKP2 = BKP1
	   BKP1 = BK
	   BK = 2*(K+1)*BKP1/X - BKP2 + TINY*M
	   IF(K.EQ.N) BN = BK
	   IF(K.GT.0.AND.MOD(K,2).EQ.0)THEN
	      T = T + 2*BK
	      SIG = -SIG
	      Y = Y + SIG*2.D0*BK/K
	   ENDIF
	   IF(K.EQ.0)T = T + BK
	ENDDO
	GAMMA = 0.57721566490153286D0
	Y = 2.D0/PI*( LOG(X/2.) + GAMMA )*BK - 4.D0/PI*Y
	JN = BN/T
	J0 = BK/T
	J1 = BKP1/T
	Y0 = Y/T
	IF(N.GT.0)THEN
	    YKM1 = Y0
	    YK = (J1*Y0 - 2.D0/(PI*X))/J0
	    DO K = 2 , N
	      YKM2 = YKM1
	      YKM1 = YK
	      YK = 2.D0*(K-1)*YKM1/X - YKM2
	    ENDDO
	    YN = YK
	ELSE
	    YN = Y0
	ENDIF
	CYBESRH0 = CMPLX(JN ,-YN)
	RETURN
	END
C***********************************************************************
	REAL FUNCTION FUN(X)
	IMPLICIT NONE
	COMMON/AB/A,B
	REAL X,A,B
	 FUN = SQRT(1.-B*B/A/A+B*B/(A*A-X*X))
	RETURN
	END
c***********************************************************************
	SUBROUTINE QGAUS(A,B,S)
	IMPLICIT NONE
	INTEGER J
	REAL S,FUN,X(5),W(5),XM,XR,DX,A,B
	EXTERNAL FUN
	DATA X/.1488743389,.4333953941,.6794095682,
     *    .8650633666,.9739065285/
	DATA W/.2955242247,.2692667193,.2190863625,
     *    .1494513491,.0666713443/
	XM = 0.5*(B+A)
	XR = 0.5*(B-A)
	S = 0.0
	DO J = 1 , 5
	  DX = XR*X(J)
	  S = S+W(J)*(FUN(XM+DX)+FUN(XM-DX))
	ENDDO
	S=XR*S
	RETURN
	END
C***********************************************************************
