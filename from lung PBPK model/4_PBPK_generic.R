#Making dose interval calculation automatic using dose_int

#ODEs
PBPK = function(times, y, parms){ with(as.list(y, parms), { 
  
  # General equations = Q(Carterial - Ctissue/Kp * BP)
  # Venous = sum of tissues - Qcardiac * Cvenous
  # Arterial = Qlung(Clung/Kp*BP) - Qc * Carterial
  
  # # iv infusion on
  R0_inf =  if(admin == "iv") {
    R0_inf = R0
  } else {
    R0_inf = 0
  }

  #oral dosing on
  if(admin == "oral"){
      FA = FA} else {
      FA = 0
    }

   
  # Oral compartment
  # Oral compartment
  dOral =  (FA* R0) * (times<tend |(times >dose_int) & 
                         (times <  dose_int  + tend)|(times >2*dose_int) &
                         (times < 2*dose_int + tend)|(times >3*dose_int) & 
                         (times < 3*dose_int + tend)|(times >4*dose_int) & 
                         (times < 4*dose_int + tend)|(times >5*dose_int) &
                         (times < 5*dose_int + tend)|(times >6*dose_int) &
                         (times < 6*dose_int + tend)|(times >7*dose_int) & 
                         (times < 7*dose_int + tend)|(times >8*dose_int) & 
                         (times < 8*dose_int + tend) )- (ka*Oral)
  
  
  
  # dOral =  ((FA* R0) * (times<tend |(times >dose_int) & 
  #                        (times <  dose_int  + tend)|(times >2*dose_int) &
  #                        (times < 2*dose_int + tend)|(times >3*dose_int) & 
  #                        (times < 3*dose_int + tend)|(times >4*dose_int) & 
  #                        (times < 4*dose_int + tend)|(times >5*dose_int) &
  #                        (times < 5*dose_int + tend)|(times >6*dose_int) &
  #                        (times < 6*dose_int + tend)|(times >7*dose_int) & 
  #                        (times < 7*dose_int + tend)|(times >8*dose_int) & 
  #                        (times < 8*dose_int + tend) )- (ka*Oral))
  # 
  #### BLOOD COMPARTMENTS
  # Venous blood
  dvenous =  ((Qadipose    * (adipose/Vadipose/(Fractions[1,'Partition.coefficient'] * fup)* BP) +   # 
                 Qkidney   * (kidney/Vkidney/(Fractions[6,'Partition.coefficient'] * fup)  * BP) +     # 
                 Qmuscle   * (muscle/Vmuscle/(Fractions[9,'Partition.coefficient'] * fup)* BP)   +     #   
                 Qbrain    * (brain/Vbrain/(Fractions[3,'Partition.coefficient'] * fup)* BP)     +       #  
                 Qheart    *(heart/Vheart/(Fractions[5,'Partition.coefficient'] * fup)* BP)      +        #
                 Qskin     * (skin/Vskin/(Fractions[10,'Partition.coefficient'] * fup)* BP)      +        # 
                 Qbone     * (bone/Vbone/(Fractions[2,'Partition.coefficient'] * fup)* BP)       +         # 
                 Qlivertot *(liver/Vliver/(Fractions[7,'Partition.coefficient'] * fup)* BP)      +        #
                 Qrest     * (rest/Vrest/(Fractions[2,'Partition.coefficient'] * fup)* BP))      - 
                (Qlung     * venous/Vblv)                                                        +
                ka * Oral                                                                        +
                (R0_inf) * (times<tend |(times >dose_int) & 
                              (times <  dose_int  + tend)|(times >2*dose_int) &
                              (times < 2*dose_int + tend)|(times >3*dose_int) &
                              (times < 3*dose_int + tend)|(times >4*dose_int) & 
                              (times < 4*dose_int + tend)|(times >5*dose_int) &
                              (times < 5*dose_int + tend)|(times >6*dose_int) &
                              (times < 6*dose_int + tend)|(times >7*dose_int) &
                              (times < 7*dose_int + tend)|(times >8*dose_int) &
                              (times < 8*dose_int + tend) ))

  
  # arterial blood 
  darterial = F_QRUB * Qlung * (RUB/VRUB) +
    F_QLUB * Qlung * (LUB/VLUB) + 
    F_QRMB * Qlung * (RMB/VRMB) + 
    F_QLMB * Qlung * (LMB/VLMB) +
    F_QRLB * Qlung * (RLB/VRLB) + 
    F_QLLB * Qlung * (LLB/VLLB)    - 
    Qc *  (arterial/Vbla) 
  
  ######TISSUE COMPARTMENTS
  
  # Adipose
  dadipose = Qadipose * (arterial/Vbla - adipose/Vadipose/(Fractions[1,'Partition.coefficient'] * fup)* BP )
  
  # Kidneys  
  dkidney = Qkidney * (arterial/Vbla - kidney/Vkidney/(Fractions[6,'Partition.coefficient'] * fup)* BP)  - 
    CLkid*(kidney/Vkidney/(Fractions[6,'Partition.coefficient'] * fup)* BP)
  
  # Muscle
  dmuscle = Qmuscle * (arterial/Vbla - muscle/Vmuscle/(Fractions[9,'Partition.coefficient'] * fup)* BP)  
  
  #Brain
  dbrain = Qbrain * (arterial/Vbla - brain/Vbrain/(Fractions[3,'Partition.coefficient'] * fup)* BP)
  
  #Heart
  dheart = Qheart * (arterial/Vbla - heart/Vheart/(Fractions[5,'Partition.coefficient'] * fup)* BP) 
  
  #Skin
  dskin = Qskin * (arterial/Vbla - skin/Vskin/(Fractions[10,'Partition.coefficient'] * fup)* BP)    # skin extracellular tissue, with perfusion and partitioning
  
  #Bone
  dbone = Qbone * (arterial/Vbla - bone/Vbone/(Fractions[2,'Partition.coefficient'] * fup)* BP)  
  
  #Gut
  dgut = Qgut * (arterial/Vbla) - Qgut * gut/Vgut/(Fractions[4,'Partition.coefficient'] * fup)* BP   
  
  #Spleen
  dspleen = Qspleen * (arterial/Vbla - spleen/Vspleen/(Fractions[11,'Partition.coefficient'] * fup)* BP)   
  
  # Liver
  dliver = hepatic_artery * (arterial/Vbla) +                                                       # hepatic artery 
    (  Qspleen * (spleen/Vspleen /(Fractions[11,'Partition.coefficient'] * fup)* BP) + 
         Qgut    * (gut/Vgut/(Fractions[4,'Partition.coefficient'] * fup)* BP))        -        #sum of spleen,stomach and intestine 
    Qlivertot  * (liver/Vliver /(Fractions[7,'Partition.coefficient'] * fup)* BP)    -        #minus wh
    CL         * (liver/Vliver/(Fractions[7,'Partition.coefficient'] * fup)* BP)               # hepatic artery + sum of spleen,stomach and intestine minus clearance
  
  # Rest of body
  drest = Qrest * (arterial/Vbla - rest/Vrest/(kpu_rest * fup)*BP)
  #drest = Qrest * (arterial/Vbla - rest/Vrest/mean(Fractions[,'Kp'], na.rm = T)*BP)
  ##### 
  
  #Lung part
  
  
  #Active
  LMF_CL_F_EFX
  LMF_CL_F_IFX 
  
  LMF_CL_AM_EFX 
  LMF_CL_AM_IFX #########
  
  
  #### ***Right lung *******************************
  #UPPER zone
  # Lung capillaries
  dRUB = QRUB* (venous/Vblv - RUB/VRUB)         +                ## Blood entering Q*Cv and leaving Q*Crub the RUB (lung blood) 
    phfactor_interstitium * RUB_I_TPD *(RUI/VRUI)  -             ## Passive transcellullar diffusion to interstitium
    phfactor_capillary  * RUB_I_TPD * (RUB/VRUB*fup*BP) +         ## Passive paracellular diffusion to interstitium
    RUB_I_PPD *(RUI/VRUI - RUB/VRUB *fup*BP)
  
  # Lung Interstitium
  dRUI = phfactor_capillary  * RUB_I_TPD * (RUB/VRUB*fup*BP) -
    phfactor_interstitium * RUB_I_TPD *(RUI/VRUI)         + 
    RUB_I_PPD *(RUB/VRUB *fup*BP - RUI/VRUI)               -
    phfactor_interstitium * RUI_F_TPD *(RUI/VRUI)         +
    phfactor_ELF * RUI_F_TPD *(RUF/VRUF)                  +
    RUI_F_PPD *(RUF/VRUF - RUI/VRUI)                      +
    RUF_CL_F_EFX*RUF/VRUF                                 -
    RUF_CL_F_IFX*RUI/VRUI
  
  
  # Epithelial Lining Fluid Lung  
  dRUF = phfactor_interstitium * RUI_F_TPD *(RUI/VRUI) -
    phfactor_ELF * RUI_F_TPD *(RUF/VRUF)               +
    RUI_F_PPD *(RUI/VRUI- RUF/VRUF)                    -
    phfactor_ELF * RUF_AM_TPD *(RUF/VRUF)              +
    phfactor_AM  * RUF_AM_TPD *(RUM/VRUM)              +
    RUF_AM_TPD   *(RUM/VRUM - RUF/VRUF)                -
    RUF_CL_F_EFX*RUF/VRUF                              +
    RUF_CL_F_IFX*RUI/VRUI                              -
    RUF_CL_AM_IFX*RUF/VRUF                             +
    RUF_CL_AM_EFX*RUM/VRUM
  
  # Alveolar Macrophages
  dRUM = phfactor_ELF * RUF_AM_TPD *(RUF/VRUF)         -
    phfactor_AM  * RUF_AM_TPD *(RUM/VRUM)              +
    RUF_AM_TPD   *(RUF/VRUF - RUM/VRUM)                +
    RUF_CL_AM_IFX*RUF/VRUF                             -
    RUF_CL_AM_EFX*RUM/VRUM
  
  ###
  # MIDDLE Right zone
  # Lung capillaries
  dRMB = QRMB* (venous/Vblv - RMB/VRMB)         +                ## Blood entering Q*Cv and leaving Q*Crub the RUB (lung blood) 
    phfactor_interstitium * RMB_I_TPD *(RMI/VRMI)  -             ## Passive transcellullar diffusion to interstitium
    phfactor_capillary  * RMB_I_TPD * (RMB/VRMB*fup*BP) +         ## Passive paracellular diffusion to interstitium
    RMB_I_PPD *(RMI/VRMI - RMB/VRMB *fup*BP)
  
  # Lung Interstitium
  dRMI = phfactor_capillary  * RMB_I_TPD * (RMB/VRMB*fup*BP) -
    phfactor_interstitium * RMB_I_TPD *(RMI/VRMI)            + 
    RMB_I_PPD *(RMB/VRMB *fup*BP - RMI/VRMI)                 -
    phfactor_interstitium * RMI_F_TPD *(RMI/VRMI)         +
    phfactor_ELF * RMI_F_TPD *(RMF/VRMF)                  +
    RMI_F_PPD *(RMF/VRMF - RMI/VRMI)                      +
    RMF_CL_F_EFX*RMF/VRMF                                 -
    RMF_CL_F_IFX*RMI/VRMI
  
  # Epithelial Lining Fluid Lung  
  dRMF = phfactor_interstitium * RMI_F_TPD *(RMI/VRMI) -
    phfactor_ELF * RMI_F_TPD *(RMF/VRMF)               +
    RMI_F_PPD *(RMI/VRMI- RMF/VRMF)                    -
    phfactor_ELF * RMF_AM_TPD *(RMF/VRMF)              +
    phfactor_AM  * RMF_AM_TPD *(RMM/VRMM)              +
    RMF_AM_TPD   *(RMM/VRMM - RMF/VRMF)                -
    RMF_CL_F_EFX*RMF/VRMF                              +
    RMF_CL_F_IFX*RMI/VRMI                              -
    RMF_CL_AM_IFX*RMF/VRMF                             +
    RMF_CL_AM_EFX*RMM/VRMM
  
  # Alveolar Macrophages
  dRMM = phfactor_ELF * RMF_AM_TPD *(RMF/VRMF)         -
    phfactor_AM  * RMF_AM_TPD *(RMM/VRMM)              +
    RMF_AM_TPD   *(RMF/VRMF - RMM/VRMM)                +
    RMF_CL_AM_IFX*RMF/VRMF                             -
    RMF_CL_AM_EFX*RMM/VRMM
  
  #####
  #LOWER Right Zone
  
  # Lung capillaries
  dRLB = QRLB* (venous/Vblv - RLB/VRLB)         +                ## Blood entering Q*Cv and leaving Q*Crub the RUB (lung blood) 
    phfactor_interstitium * RLB_I_TPD *(RLI/VRLI)  -             ## Passive transcellullar diffusion to interstitium
    phfactor_capillary  * RLB_I_TPD * (RLB/VRLB*fup*BP) +         ## Passive paracellular diffusion to interstitium
    RLB_I_PPD *(RLI/VRLI - RLB/VRLB *fup*BP)
  
  # Lung Interstitium
  dRLI = phfactor_capillary  * RLB_I_TPD * (RLB/VRLB*fup*BP) -
    phfactor_interstitium * RLB_I_TPD *(RLI/VRLI)         + 
    RLB_I_PPD *(RLB/VRLB *fup*BP - RLI/VRLI)                 -
    phfactor_interstitium * RLI_F_TPD *(RLI/VRLI)         +
    phfactor_ELF * RLI_F_TPD *(RLF/VRLF)                  +
    RLI_F_PPD *(RLF/VRLF - RLI/VRLI)                      +
    RLF_CL_F_EFX*RLF/VRLF                                 -
    RLF_CL_F_IFX*RLI/VRLI
  
  # Epithelial Lining Fluid Lung  
  dRLF = phfactor_interstitium * RLI_F_TPD *(RLI/VRLI) -
    phfactor_ELF * RLI_F_TPD *(RLF/VRLF)               +
    RLI_F_PPD    *(RLI/VRLI- RLF/VRLF)                    -
    phfactor_ELF * RLF_AM_TPD *(RLF/VRLF)              +
    phfactor_AM  * RLF_AM_TPD *(RLM/VRLM)              +
    RLF_AM_TPD   *(RLM/VRLM - RLF/VRLF)                -
    RLF_CL_F_EFX*RLF/VRLF                              +
    RLF_CL_F_IFX*RLI/VRLI                              -
    RLF_CL_AM_IFX*RLF/VRLF                             +
    RLF_CL_AM_EFX*RLM/VRLM
  
  # Alveolar Macrophages
  dRLM = phfactor_ELF * RLF_AM_TPD *(RLF/VRLF)         -
    phfactor_AM  * RLF_AM_TPD *(RLM/VRLM)              +
    RLF_AM_TPD   *(RLF/VRLF - RLM/VRLM)                +
    RLF_CL_AM_IFX*RLF/VRLF                             -
    RLF_CL_AM_EFX*RLM/VRLM
  
  #### ***Left lung *******************************
  #UPPER left zone
  
  #UPPER zone
  # Lung capillaries
  dLUB = QLUB* (venous/Vblv - LUB/VLUB)         +                ## Blood entering Q*Cv and leaving Q*Crub the RUB (lung blood) 
    phfactor_interstitium   * LUB_I_TPD *(LUI/VLUI)  -             ## Passive transcellullar diffusion to interstitium
    phfactor_capillary      * LUB_I_TPD * (LUB/VLUB*fup*BP) +         ## Passive paracellular diffusion to interstitium
    LUB_I_PPD *(LUI/VLUI    - LUB/VLUB *fup*BP)
  
  # Lung Interstitium
  dLUI = phfactor_capillary  * LUB_I_TPD * (LUB/VLUB*fup*BP)   -
    phfactor_interstitium    * LUB_I_TPD * (LUI/VLUI)          + 
    LUB_I_PPD                * (LUB/VLUB *  fup*BP - LUI/VLUI) -
    phfactor_interstitium    * LUI_F_TPD * (LUI/VLUI)          +
    phfactor_ELF * LUI_F_TPD * (LUF/VLUF)                      + 
    LUI_F_PPD                * (LUF/VLUF - LUI/VLUI)           +
    LUF_CL_F_EFX*LUF/VLUF                                      -
    LUF_CL_F_IFX*LUI/VLUI
  
  # Epithelial Lining Fluid Lung  
  dLUF = phfactor_interstitium * LUI_F_TPD *(LUI/VLUI) -
    phfactor_ELF * LUI_F_TPD   *(LUF/VLUF)             +
    LUI_F_PPD    *(LUI/VLUI - LUF/VLUF)                -
    phfactor_ELF * LUF_AM_TPD *(LUF/VLUF)              +
    phfactor_AM  * LUF_AM_TPD *(LUM/VLUM)              +
    LUF_AM_TPD   *(LUM/VLUM - LUF/VLUF)                -
    LUF_CL_F_EFX*LUF/VLUF                              +
    LUF_CL_F_IFX*LUI/VLUI                              -
    LUF_CL_AM_IFX*LUF/VLUF                             +
    LUF_CL_AM_EFX*LUM/VLUM
  
  # Alveolar Macrophages
  dLUM = phfactor_ELF * LUF_AM_TPD *(LUF/VLUF)         -
    phfactor_AM  * LUF_AM_TPD *(LUM/VLUM)              +
    LUF_AM_TPD   *(LUF/VLUF - LUM/VLUM)                +
    LUF_CL_AM_IFX*LUF/VLUF                             -
    LUF_CL_AM_EFX*LUM/VLUM
  
  ####
  # MIDDLE Left zone
  # Lung capillaries
  dLMB = QLMB* (venous/Vblv - LMB/VLMB)         +                ## Blood entering Q*Cv and leaving Q*Crub the RUB (lung blood) 
    phfactor_interstitium * LMB_I_TPD * (LMI/VLMI)  -             ## Passive transcellullar diffusion to interstitium
    phfactor_capillary    * LMB_I_TPD * (LMB/VLMB*fup*BP) +         ## Passive paracellular diffusion to interstitium
    LMB_I_PPD *(LMI/VLMI - LMB/VLMB *fup*BP)
  
  # Lung Interstitium
  dLMI = phfactor_capillary  * LMB_I_TPD * (LMB/VLMB*fup*BP) -
    phfactor_interstitium    * LMB_I_TPD *(LMI/VLMI)         + 
    LMB_I_PPD *(LMB/VLMB * fup * BP - LMI/VLMI)              -
    phfactor_interstitium * LMI_F_TPD *(LMI/VLMI)            +
    phfactor_ELF * LMI_F_TPD *(LMF/VLMF)                     +
    LMI_F_PPD *(LMF/VLMF - LMI/VLMI)                         +
    LMF_CL_F_EFX*LMF/VLMF                                    -
    LMF_CL_F_IFX*LMI/VLMI
  
  # Epithelial Lining Fluid Lung  
  dLMF = phfactor_interstitium * LMI_F_TPD *(LMI/VLMI) -
    phfactor_ELF * LMI_F_TPD *(LMF/VLMF)               +
    LMI_F_PPD    *(LMI/VLMI- LMF/VLMF)                 -
    phfactor_ELF * LMF_AM_TPD *(LMF/VLMF)              +
    phfactor_AM  * LMF_AM_TPD *(LMM/VLMM)              +
    LMF_AM_TPD   *(LMM/VLMM - LMF/VLMF)                -
    LMF_CL_F_EFX*LMF/VLMF                              +
    LMF_CL_F_IFX*LMI/VLMI                              -
    LMF_CL_AM_IFX*LMF/VLMF                             +
    LMF_CL_AM_EFX*LMM/VLMM
  
  # Alveolar Macrophages
  dLMM = phfactor_ELF * LMF_AM_TPD *(LMF/VLMF)         -
    phfactor_AM  * LMF_AM_TPD * (LMM/VLMM)             +
    LMF_AM_TPD   *(LMF/VLMF - LMM/VLMM)                +
    LMF_CL_AM_IFX*LMF/VLMF                             -
    LMF_CL_AM_EFX*LMM/VLMM
  
  #####
  #LOWER Left Zone
  
  # Lung capillaries
  dLLB = QLLB* (venous/Vblv - LLB/VLLB)         +                ## Blood entering Q*Cv and leaving Q*Crub the RUB (lung blood) 
    phfactor_interstitium * LLB_I_TPD * (LLI/VLLI)  -             ## Passive transcellullar diffusion to interstitium
    phfactor_capillary    * LLB_I_TPD * (LLB/VLLB*fup*BP) +         ## Passive paracellular diffusion to interstitium
    LLB_I_PPD *(LLI/VLLI  - LLB/VLLB *fup*BP)
  
  # Lung Interstitium
  dLLI = phfactor_capillary  * LLB_I_TPD * (LLB/VLLB*fup*BP) -
    phfactor_interstitium * LLB_I_TPD *(LLI/VLLI)            + 
    LLB_I_PPD *(LLB/VLLB *fup*BP - LLI/VLLI)                 -
    phfactor_interstitium * LLI_F_TPD *(LLI/VLLI)            +
    phfactor_ELF * LLI_F_TPD *(LLF/VLLF)                     +
    LLI_F_PPD *(LLF/VLLF - LLI/VLLI)                         +
    LLF_CL_F_EFX*LLF/VLLF                                    -
    LLF_CL_F_IFX*LLI/VLLI
  
  
  # Epithelial Lining Fluid Lung  
  dLLF = phfactor_interstitium * LLI_F_TPD *(LLI/VLLI) -
    phfactor_ELF * LLI_F_TPD *(LLF/VLLF)               +
    LLI_F_PPD    *(LLI/VRLI- LLF/VLLF)                 -
    phfactor_ELF * LLF_AM_TPD *(LLF/VLLF)              +
    phfactor_AM  * LLF_AM_TPD *(LLM/VLLM)              +
    LLF_AM_TPD   *(LLM/VLLM - LLF/VLLF)                -
    LLF_CL_F_EFX*LLF/VLLF                              +
    LLF_CL_F_IFX*LLI/VLLI                              -
    LLF_CL_AM_IFX*LLF/VLLF                             +
    LLF_CL_AM_EFX*LLM/VLLM
  
  
  # Alveolar Macrophages
  dLLM = phfactor_ELF * LLF_AM_TPD *(LLF/VLLF)         -
    phfactor_AM  * LLF_AM_TPD *(LLM/VLLM)              +
    LLF_AM_TPD   *(LLF/VLLF - LLM/VLLM)                +
    LLF_CL_AM_IFX*LLF/VLLF                             -
    LLF_CL_AM_EFX*LLM/VLLM
  
  ####
  
  
  
  
  
  list(c(  dOral,dvenous, darterial, dadipose, dkidney, dmuscle, dbrain,dheart, dskin,dbone,dgut,dspleen,dliver, drest, 
           dRMB,dRMI,dRMF, dRMM ,dRUB,dRUI,dRUF,dRUM , dRLB,dRLI,dRLF,dRLM,
           dLMB,dLMI,dLMF, dLMM ,dLUB,dLUI,dLUF,dLUM, dLLB,dLLI,dLLF,dLLM))
}) 
} 


#-------------------------------------------------
#Initial conditions

yini = c(  Oral = 0,venous = 0, arterial =0, adipose=0, kidney=0, muscle=0, brain=0,heart=0, skin=0,bone=0 ,gut=0,spleen=0,liver=0, rest = 0, 
           RMB = 0,RMI=0, RMF=0, RMM=0,RUB = 0, RUI =0,RUF = 0, RUM = 0 , RLB = 0,RLI = 0, RLF = 0, RLM = 0,
           LMB = 0, LMI=0, LMF=0, LMM=0, LUB = 0, LUI =0, LUF = 0, LUM = 0, LLB = 0, LLI = 0, LLF = 0, LLM = 0)

#---------------------------------------------------

# Infusion 

R0= dose/tend # Amount infused per hr (in line with the dosing from the clinical study)---- Gotfried, M. H., Danziger, L. H., & Rodvold, K. A. (2001). 

# Times
times = seq(from = 0, to = 120, by = 0.005) # time sequence (hr) 

#----------------------------------------------

# Perfusion in L/h
# Fraction * Qc / Qtot
Qc = 308.8  # Cardiac output  (L/h)


Qadipose  = 0.05     * Qc
Qskin     = 0.05     * Qc
Qspleen   = 0.017231 * Qc
Qlung     = 1        * Qc
Qheart    = 0.04     * Qc
Qkidney   = 0.19     * Qc
Qbrain    = 0.12     * Qc 
Qmuscle   = 0.17     * Qc
Qgut      = 0.146462 * Qc
Qlivertot = 0.215385 * Qc
Qbone     = 0.05     * Qc
Qrest     = 0.114615 * Qc

hepatic_artery = Qlivertot - Qspleen - Qgut
portal_vein    = Qspleen + Qgut 

Qtot = (Qadipose + Qskin + Qbrain + Qheart + Qkidney + Qmuscle + Qbone + Qrest + Qlivertot)/Qc # All Q Fractions added up, (not included lung!)

isTRUE(Qtot == 1) #Sanity check! If false, Qrest can be adpated if neccesary


####Perfusion
#-----------------------------------------------------
##### Fraction perfusion in the lung REF: Bryan, et. al [doi 10.1152/jappl.1964.19.3.395]
#Reported Q in lung zones:
#total in lung = 360 L/h
#upper zone  = 41.76 L/h
#Mid zone    = 106.92 L/h
#lower zone  = 211.32 L/h
F_QRUB = 0.058
F_QLUB = 0.058
F_QRMB = 0.1485
F_QLMB = 0.1485
F_QRLB = 0.2935
F_QLLB = 0.2935

Qtot_lung = F_QRUB + F_QLUB + F_QRMB + F_QLMB + F_QRLB + F_QLLB

isTRUE(Qtot_lung == 1) #Sanity check! 

QRUB = F_QRUB * Qlung
QLUB = F_QLUB * Qlung
QRMB = F_QRMB  * Qlung
QLMB = F_QLMB  * Qlung
QRLB = F_QRLB  * Qlung
QLLB = F_QLLB  * Qlung


#-----------------------------------------------------
# Fractional Volumes (L)
# Fractional/total volume * BW


Vblv     = 0.0514   * BW   # Volume veins          
Vbla     = 0.0257   * BW   # Volume arteries       
Vadipose = 0.213    * BW 
Vskin    = 0.0371   * BW
Vliver   = 0.021    * BW
Vlung    = 0.0076   * BW ##########!!!!!!!!!!!
Vheart   = 0.0047   * BW
Vkidney  = 0.0044   * BW
Vbrain   = 0.02     * BW
Vspleen  = 0.0026   * BW
Vmuscle  = 0.4      * BW 
Vgut     = 0.0171   * BW 
Vbone    = 0.085629 * BW 
Vrest    = 0.109771 * BW 

Vtot = (Vblv + Vbla + Vadipose + Vskin + Vliver + Vlung + Vheart + Vkidney + Vbrain + Vspleen + Vmuscle + Vgut + Vbone + Vrest) / BW
isTRUE(Vtot == 1) #Sanity check! If false, Vrest can be adpated if neccesary



#Lung Section
#---------------------------------------------------
#Lung specific Volumes in L, Volume[mL] * lung zone
#B = blood, I= interstitium,  F = fluid, M = macrophages

#total lung physiology
Surface_Lung      = 140 * 10^4     #cm^2 maximal alveolar surface (extended lung during inhalation) Gaohua et al [doi:10.1002/psp4.12034]
V_interstitium    = 0.2 * Vlung      #L Total interstitium volym (= 20% of total lung volume)         Heiskanen et al [doi:10.2174/138161209787581968]
V_PBR             = 89  * 10^-3     #L Total volume of blood in lung **** Currently also including upper and lower airways (16.67%) ***** Gaohua et al [doi:10.1002/psp4.12034
V_ELF             = 25  * 10^-3     #L Total ELF volume                                              Gaohua et al [doi:10.1002/psp4.12034]

#Split volume fractions  # Assigned % of total lung volume by zone (upper,mid, low), divided by to to get lungs seperatley REF:Bryan et al. [doi 10.1152/jappl.1964.19.3.395]
Split_U = 0.25/2
Split_M = 0.36/2
Split_L = 0.39/2


#Surface areas
A_surface = 140 * 10^4   # Alveolar surface one lung area in cm
B_surface = 140 * 10^4 # A_surface    # area of surface blood in cm, assumed to be equal to alveolar surface
AM_surface = 0.00659     #surface area per macrophage in cm
#Macrophages
A_M_F  <- 1.49 *10^6 * 1 / 10^-4 # amount of macrophages in ELF, 1.5 million per 100 mcl ELF
V_M    <- 4989.9 *10^-15         # 1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3
Pro_AM <- 300 * 10^-9            # mg protein/macrophage

#Transport
#passive diffusion (PD) Ref: Yamamoto, et al. [doi: https://doi.org/10.1002/psp4.12250]

#Transcellular:
T_PD = 0.5*10^(0.939 *LogP -6.210) * 0.998* 0.06 # Trancelluar passive diffusion L/h/cm2
#Paracellular

Daq = 10^ (-4.113 - 0.4609 * log10(MW)) # Aquous solubility based on Molecular weight in cm^2/s
P_PD = (Daq/1) * 0.06 * (0.016/100) # Paracellular diffusion from ml/min to l/h  * 0.016% of surface area, needs to be divided by thickness of cell

Th_B = 0.5 * 10 ^-4      # thickness blood endothelial in cm REF
Th_A = 0.3 * 10 ^-4       # thickness pneumocytes in cm   REF Eixarch et al [DOI: 10.2174/18750443010030100001]



#Active transport
#*************************************************************************


# taget site pH's
pH_ELF = 6.9        # lower in disease
pH_interstitium=7.4   # can differ e.g. diet and disease 
pH_capillary=7.4    # physiological pH
pH_lysosome = 5     # 4-5
pH_cytosol = 7.4    # between 7-7.4

# pH factors
phfactor_ELF = (10^(pka1-7.4)+1) / (10^(pka1-pH_ELF)+1)# pHfactor from ELF
phfactor_interstitium = (10^(7.4-pka2)+1) / (10^(pH_interstitium-pka2)+1)# pHfactor from the interstitium
phfactor_capillary = (10^(7.4-pka2)+1) / (10^(pH_capillary-pka2)+1)# pHfactor from blood
phfactor_AM = (10^(7.4-pka2)+1) / (10^(pH_cytosol-pka2)+1)# pHfactor from cytosol 

phfactor_lysosome = (10^(pka1-7.4)+1) / (10^(pka1-pH_lysosome)+1)# pHfactor to lysosomes



#******* Right lung **********

##### Upper zone

VRUB = V_PBR * Split_U           #(L) Right-Upper-Blood volume.  ---- Gaohua, L., et al.(2015).
VRUI = V_interstitium *Split_U   #(L) Right-Upper-Interstitium volume. ---- Gaohua, L., et al.(2015)                    
VRUF = V_ELF * Split_U           #(L) Right-Upper-ELF volume  ---- Gaohua, L., et al.(2015)

A_RUM = A_M_F * VRUF             # amount of macrophages in ELF, 1.5 million per 100 mcl ELF
VRUM  = A_RUM * V_M               # 1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3

#transport
RUB_I_TPD = T_PD *B_surface*Split_U       #l/h trancellullar Diffusion of blood <-> interstitium
RUB_I_PPD = P_PD/Th_B*B_surface*Split_U   #l/h paracellular  Diffusion of blood <-> interstitium  

RUI_F_TPD = T_PD * A_surface * Split_U       #l/h trancellullar Diffusion of interstitium <-> ELF
RUI_F_PPD = P_PD/Th_A * A_surface * Split_U   #l/h paracellular  Diffusion of interstitium <-> ELF

RUF_AM_TPD = 2*T_PD *AM_surface*A_RUM       #l/h tranMEMBRANE Diffusion of ELF <-> AM (*2 to compenstae for it only being 1 membrane)
#Active
RUF_CL_F_EFX = ACTIVE_ON*(Papp_F_EFX - T_PD - P_PD/Th_A)*A_surface * Split_U
RUF_CL_F_IFX = ACTIVE_ON*(Papp_F_IFX - T_PD - P_PD/Th_A)*A_surface * Split_U

RUF_CL_AM_EFX = ACTIVE_ON*((Papp_AM_EFX*Pro_AM*A_RUM- 2*T_PD)*AM_surface*A_RUM)
RUF_CL_AM_IFX = ACTIVE_ON*((Papp_AM_IFX*Pro_AM*A_RUM- 2*T_PD)*AM_surface*A_RUM)



# Middle zone

VRMB = V_PBR * Split_M           #(L) Right-Middle-Blood volume
VRMI = V_interstitium * Split_M  #(L) Right-Middle-Interstitium volume
VRMF = V_ELF * Split_M           #(L) Right-Middle-ELF volume

A_RMM = A_M_F * VRMF #                           amount of macrophages in ELF, 1.5 million per 100 mcl ELF
VRMM  = A_RMM * V_M  # 1 human AM = 4989.9 cubic micromole ---- Krombach, F., et al. (1997).                        1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3

#Transport
RMB_I_TPD = T_PD *B_surface*Split_M       #l/h trancellullar Diffusion of blood <-> interstitium
RMB_I_PPD = P_PD/Th_B*B_surface*Split_M   #l/h paracellular  Diffusion of blood <-> interstitium  

RMI_F_TPD = T_PD * A_surface * Split_M       #l/h trancellullar Diffusion of interstitium <-> ELF
RMI_F_PPD = P_PD/Th_A * A_surface * Split_M   #l/h paracellular  Diffusion of interstitium <-> ELF

RMF_AM_TPD = 2*T_PD *AM_surface*A_RMM       #l/h tranMEMBRANE Diffusion of ELF <-> AM (*2 to compenstae for it only beeing 1 membrane)

#Active
RMF_CL_F_EFX = ACTIVE_ON*(Papp_F_EFX - T_PD - P_PD/Th_A)*A_surface * Split_M
RMF_CL_F_IFX = ACTIVE_ON*(Papp_F_IFX - T_PD - P_PD/Th_A)*A_surface * Split_M

RMF_CL_AM_EFX = ACTIVE_ON*((Papp_AM_EFX*Pro_AM*A_RMM- 2*T_PD)*AM_surface*A_RMM)
RMF_CL_AM_IFX = ACTIVE_ON*((Papp_AM_IFX*Pro_AM*A_RMM- 2*T_PD)*AM_surface*A_RMM)
#Lower zone
#QRLB = (3.522/2)*60        #(L/H) Perfusion Right Upper zone ---- Bryan, A. C., et al. (1964).

VRLB = V_PBR * Split_L           #(L) Right-Lower-Blood volume
VRLI = V_interstitium * Split_L          #(L) Right-Lower-Interstitium volume
VRLF = V_ELF * Split_L          #(L) Right-Lower-ELF volume

A_RLM = A_M_F * VRLF           # amount of macrophages in ELF, 1.5 million per 100 mcl ELF
VRLM  = A_RLM * V_M              # 1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3

#Transport
RLB_I_TPD = T_PD *B_surface*Split_L       #l/h trancellullar Diffusion of blood <-> interstitium
RLB_I_PPD = P_PD/Th_B*B_surface*Split_L   #l/h paracellular  Diffusion of blood <-> interstitium  

RLI_F_TPD = T_PD * A_surface * Split_L       #l/h trancellullar Diffusion of interstitium <-> ELF
RLI_F_PPD = P_PD/Th_A * A_surface * Split_L   #l/h paracellular  Diffusion of interstitium <-> ELF

RLF_AM_TPD = 2*T_PD *AM_surface*A_RLM       #l/h tranMEMBRANE Diffusion of ELF <-> AM (*2 to compenstae for it only beeing 1 membrane)

#Active
RLF_CL_F_EFX = ACTIVE_ON*(Papp_F_EFX - T_PD - P_PD/Th_A)*A_surface * Split_L
RLF_CL_F_IFX = ACTIVE_ON*(Papp_F_IFX - T_PD - P_PD/Th_A)*A_surface * Split_L

RLF_CL_AM_EFX = ACTIVE_ON*((Papp_AM_EFX*Pro_AM*A_RLM- 2*T_PD)*AM_surface*A_RLM)
RLF_CL_AM_IFX = ACTIVE_ON*((Papp_AM_IFX*Pro_AM*A_RLM- 2*T_PD)*AM_surface*A_RLM)

#*********** Left lung ******************************

# Upper zone
#QLUB =(0.696/2)*60        #Perfusion Left Upper Blood (L/h) ---- Bryan, A. C., et al. (1964).
VLUB = V_PBR * Split_U
VLUI = V_interstitium * Split_U
VLUF = V_ELF * Split_U

A_LUM = A_M_F * VLUF   # amount of macrophages in ELF, 1.5 million per 100 mcl ELF
VLUM  = A_LUM * V_M  # 1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3

#Transport
LUB_I_TPD = T_PD *B_surface*Split_U       #l/h trancellullar Diffusion of blood <-> interstitium
LUB_I_PPD = P_PD/Th_B*B_surface*Split_U   #l/h paracellular  Diffusion of blood <-> interstitium  

LUI_F_TPD = T_PD * A_surface * Split_U       #l/h trancellullar Diffusion of interstitium <-> ELF
LUI_F_PPD = P_PD/Th_A * A_surface * Split_U   #l/h paracellular  Diffusion of interstitium <-> ELF

LUF_AM_TPD = 2*T_PD *AM_surface*A_LUM       #l/h tranMEMBRANE Diffusion of ELF <-> AM (*2 to compenstae for it only beeing 1 membrane)

#Active
LUF_CL_F_EFX = ACTIVE_ON*(Papp_F_EFX - T_PD - P_PD/Th_A)*A_surface * Split_U
LUF_CL_F_IFX = ACTIVE_ON*(Papp_F_IFX - T_PD - P_PD/Th_A)*A_surface * Split_U

LUF_CL_AM_EFX = ACTIVE_ON*((Papp_AM_EFX*Pro_AM*A_LUM- 2*T_PD)*AM_surface*A_LUM)
LUF_CL_AM_IFX = ACTIVE_ON*((Papp_AM_IFX*Pro_AM*A_LUM- 2*T_PD)*AM_surface*A_LUM)


# Middle zone
#QLMB =  (1.782/2)*60
VLMB =  V_PBR * Split_M
VLMI =  V_interstitium * Split_M
VLMF =  V_ELF * Split_M 

A_LMM = A_M_F * VLMF  # amount of macrophages in ELF, 1.5 million per 100 mcl ELF
VLMM = A_LMM * V_M  # 1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3

#Transport
LMB_I_TPD = T_PD *B_surface*Split_M       #l/h trancellullar Diffusion of blood <-> interstitium
LMB_I_PPD = P_PD/Th_B*B_surface*Split_M   #l/h paracellular  Diffusion of blood <-> interstitium  

LMI_F_TPD = T_PD * A_surface * Split_M       #l/h trancellullar Diffusion of interstitium <-> ELF
LMI_F_PPD = P_PD/Th_A * A_surface * Split_M   #l/h paracellular  Diffusion of interstitium <-> ELF

LMF_AM_TPD = 2*T_PD *AM_surface*A_LMM       #l/h tranMEMBRANE Diffusion of ELF <-> AM (*2 to compenstae for it only beeing 1 membrane)

#Active
LMF_CL_F_EFX = ACTIVE_ON*(Papp_F_EFX - T_PD - P_PD/Th_A)*A_surface * Split_M
LMF_CL_F_IFX = ACTIVE_ON*(Papp_F_IFX - T_PD - P_PD/Th_A)*A_surface * Split_M

LMF_CL_AM_EFX = ACTIVE_ON*((Papp_AM_EFX*Pro_AM*A_LMM- 2*T_PD)*AM_surface*A_LMM)
LMF_CL_AM_IFX = ACTIVE_ON*((Papp_AM_IFX*Pro_AM*A_LMM- 2*T_PD)*AM_surface*A_LMM)



#Lower zone
#QLLB = (3.522/2)*60
VLLB = V_PBR * Split_L 
VLLI = V_interstitium * Split_L
VLLF = V_ELF * Split_L 

A_LLM = A_M_F * VLLF # amount of macrophages in ELF, 1.5 million per 100 mcl ELF
VLLM  = A_LLM * V_M  # 1,5 * 10^6 per 100 microliter ELF, Volume per macrophage 4989.9 um3

#Transport
#Passive
LLB_I_TPD = T_PD *B_surface*Split_L       #l/h trancellullar Diffusion of blood <-> interstitium
LLB_I_PPD = P_PD/Th_B*B_surface*Split_L   #l/h paracellular  Diffusion of blood <-> interstitium  

LLI_F_TPD = T_PD * A_surface * Split_L       #l/h trancellullar Diffusion of interstitium <-> ELF
LLI_F_PPD = P_PD/Th_A * A_surface * Split_L   #l/h paracellular  Diffusion of interstitium <-> ELF

LLF_AM_TPD = 2*T_PD *AM_surface*A_LLM       #l/h tranMEMBRANE Diffusion of ELF <-> AM (*2 to compenstae for it only beeing 1 membrane)


#Active
LLF_CL_F_EFX = ACTIVE_ON*(Papp_F_EFX - T_PD - P_PD/Th_A)*A_surface * Split_L
LLF_CL_F_IFX = ACTIVE_ON*(Papp_F_IFX - T_PD - P_PD/Th_A)*A_surface * Split_L

LLF_CL_AM_EFX = ACTIVE_ON*((Papp_AM_EFX*Pro_AM*A_LLM- 2*T_PD)*AM_surface*A_LLM)
LLF_CL_AM_IFX = ACTIVE_ON*((Papp_AM_IFX*Pro_AM*A_LLM- 2*T_PD)*AM_surface*A_LLM)
#



#####



# Function solver

out = ode(func = PBPK, times = times, y = yini,
          parms = NULL)


# Dataframe ODEs simulation  
out.df = as.data.frame(out)
