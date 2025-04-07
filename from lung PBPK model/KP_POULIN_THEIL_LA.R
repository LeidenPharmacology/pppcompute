#Predicting kp using POULIN and THEIL partitioning equation [10.1038/sj.mn.7800180]
####### 
Fractions <- read.csv("PK_HUMAN_POULIN_THEIL.csv",
                   stringsAsFactors = F, sep =";", header = T )

# ### cipro


if ((pkaA > pkaB & pkaB != 0) | pkaA == 0){                     #rearranging the filled in pka's
  pka1 = pkaB
  pka2 = pkaA
} else {
  pka1 = pkaA 
  pka2 = pkaB
}


#####
### non- adipose tissue for distribution 
## Drugs Which Distribute Homogeneously Into Tissues Mainly by Passive Diffusion

P   = 10^LogP
fut = 1/(1 + ((1-fup)/fup)*0.5)

##
Ht <- 0.45
EP = (BP-(1-Ht))/Ht

pH <- 7.4




logD = 1.115*LogP - 1.35



#monoprotic acid
# logD_STR = logD - log10( 1 + 10^(pH-pka1))
# 
# #monoprotic base
# logD_STR = logD - log10( 1 + 10^(pka2-pH))
# 
# ## dioprotic acid
# logD_STR = logD - log10( 1 + 10^(pH-pka1+pH- pka2))
# 
# ## dioprotic acid
# logD_STR = logD - log10( 1 + 10^(pka1-pH + pka2 - pH))

#Zwitter
logD_STR = logD - log10( 1 + 10^(-pka2+pH+pka1-pH))






D = 10^logD_STR


#Kp = plasma partition coefficent


Kp <- c(rep(NA, times = length(Fractions$Tissue)))
for(i in 1:(length(Fractions$Tissue)-2)) {
  
  Kp[i] = if(i == 1) {
    
 
    ((D * (Fractions[i,"Vnl"]+ 0.3 * Fractions[i,"Vp"]) +
        (1 * (Fractions[i,"Vw"] + 0.7 * Fractions[i,"Vp"]))) /
      (D * (Fractions[12,"Vnl"] + 0.3 * Fractions[12,"Vp"]) + 
         (1 * (Fractions[12,"Vw"] + 0.7 * Fractions[12,"Vp"]))) )* 
      (fup/1) 
   
    
    } else {
      ((P * (Fractions[i,"Vnl"] + 0.3 * Fractions[i,"Vp"]) +
         (1 * (Fractions[i,"Vw"] + 0.7 * Fractions[i,"Vp"]))) /
        (P * (Fractions[12,"Vnl"] + 0.3 * Fractions[12,"Vp"]) + 
           (1 * (Fractions[12,"Vw"] + 0.7 * Fractions[12,"Vp"])))) * 
        (fup/fut) 
    }
}

Fractions$Kp <- Kp
Fractions$Partition.coefficient <- Kp/fup

#Vss = sum(Fractions$Volume*Fractions$Kp, na.rm = T) + Fractions$Volume[13]*EP + Fractions$Volume[12]

