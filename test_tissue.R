mod <- RxODE({
  Vc <- tv.Vc*exp(eta.Vc)
  C_centr <- centr/Vc * fu
  CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
  ke <- CL/Vc
  effDrug <- C_centr/(EC50+C_centr)
  
  d/dt(depot) <- -Ka*depot
  d/dt(centr) <- Ka*depot - ke*centr
  d/dt(eff)   <- Kin - Kout*(1-effDrug)*eff
  d/dt(auc)   <- C_centr #adding AUC into the rxode
  
  #Tissue
  d/dt(brain) <- Qbrain * (centr/Vc*BP - brain/Vbrain/(Kpubrain * fu)* BP)
  d/dt(liver) <- Qliver * (centr/Vc*BP - liver/Vliver/(Kpuliver * fu)* BP)
  d/dt(lung) <- Qlung * (centr/Vc*BP - lung/Vlung/(Kpulung * fu)* BP)
  d/dt(kidney) <- Qkidney * (centr/Vc*BP - kidney/Vkidney/(Kpukidney * fu)* BP) 
  
  auc(0) <- 0
  eff(0) <- 0
  
})

# t05 <- log(2)*vd/cl

ev <- eventTable()
ev$add.dosing(dose = 400,start.time = 0,nbr.doses = 1,dosing.to = "centr")# loading dose
ev$add.sampling(seq(0,1, by=0.005))
ev <- ev%>%et(id=1) 

Qc = 100  # Cardiac output  (L/h)
Qlung     = 1        * Qc
Qkidney   = 0.19     * Qc
Qbrain    = 0.12     * Qc 
Qliver    = 0.215385 * Qc

Vliver   = 0.021    * BW
Vlung    = 0.0076   * BW ##########!!!!!!!!!!!
Vkidney  = 0.0044   * BW
Vbrain   = 0.02     * BW

par1 <- c(Ka = 1,
          tv.CL =  7.68,
          # between subject variability
          fu = 0.985,
          tv.Vc = 51.8,
          BP = 1.08,
          Kin = 1,
          Kout = 1,
          Qlung = Qlung,
          Qkidney = Qkidney,
          Qbrain = Qbrain,
          Qliver = Qliver,
          Vlung = Vlung,
          Vkidney = Vkidney,
          Vbrain = Vbrain,
          Vliver = Vliver,
          Kpubrain = Fractions[3,'Partition.coefficient'],
          Kpuliver = Fractions[7,'Partition.coefficient'],
          Kpulung = Fractions[8,'Partition.coefficient'],
          Kpukidney = Fractions[6,'Partition.coefficient'],
          EC50 = 43)

inits <- c(depot=0,
           centr=0,
           peri=0,
           effect=0,
           brain=0,
           liver=0,
           lung=0,
           kidney=0,
           auc = 0)

omega <- diag(2)
diag(omega) <- c(0.4^2)
# # diag(omega) <- omegaList
dimnames(omega) <- list(NULL,c("eta.Vc","eta.CL"))

sim_p  <- rxSolve(mod, par1, ev, inits, omega = omega)
