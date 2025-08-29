########################to keep the mosquito population constant we are using same birth and death rates i.e., population dynamics.#########
# load libraries ----------------------------------------------------------

pacman::p_load(
  tidyverse,
  deSolve,
  plotly
)


# parameters --------------------------------------------------------------

# -------------------------
biting = 0.3
seeking = 0.1
infectivity = 0.45
alpha = biting * seeking * infectivity
k = 8 # mosquito to human ratio
sigma = 0.14  #rate from exposed to infection

params <- list(
  alpha = alpha,
  sigma = sigma,
  beta  = 0.5,
  gamma = 1/25,
  mu_m  = 1/14,
  Nh    = 15000,
  Nm    = k * 15000
)


# initial state -----------------------------------------------------------

state0 <- c(
  Sh = params$Nh - 25,  
  Ih = 25,
  Sm = params$Nm - 0.12*params$Nm,  # 12% infectious mosquitoes
  Em = 0,
  Im = 0.12*params$Nm
)


# Define equations  -------------------------------------------------------

model_function <- function(
    time,state,parameters){
  with(as.list(c(parameters,state)),{
    
    #Total population
    Nh= Sh+Ih
    Nm = Sm+ Em + Im
    births <- mu_m*Nm
    
    #Vector Equations
    
    
    dSm= births - beta*(Ih/Nh)*Sm - mu_m*Sm
    
    dEm= beta*(Ih/Nh)*Sm - mu_m*Em - Em*sigma
    
    dIm= Em*sigma - mu_m*Im
    
    
    
    #Human equations
    
    dSh= -(alpha*(Im/Nh)*Sh) + gamma*Ih
    
    dIh= (alpha*(Im/Nh)*Sh) - gamma*Ih
    
    output <- c(dSh,dIh,dSm,dEm,dIm)
    list(output)
  })
}



# Solve -------------------------------------------------------------------

times <- seq(0, 365*1, by = 1) # 1 year and daily time steps
Out <- as.data.frame(ode(y = state0, times = times, func = model_function, parms = params))


# plot --------------------------------------------------------------------

subplot(
  plot_ly(Out, x = ~time) %>%
    add_lines(y = ~Sh, name = "S_h") %>%
    add_lines(y = ~Ih, name = "I_h") %>%
    layout(title = "Human popn."),
  
  plot_ly(Out, x = ~time) %>%
    add_lines(y = ~Sm, name = "S_m") %>%
    add_lines(y = ~Em, name = "E_m") %>%
    add_lines(y = ~Im, name = "I_m") %>%
    layout(title = "Mosquito popn."),
  
  nrows = 1
)

plot1<- Out|>
  pivot_longer(
    cols = c(Sm,Em, Im, Sh, Ih),       # columns to pivot
    names_to = "Compartment",     # new column for variable names
    values_to = "Count"           # new column for values
  )

p1 <-ggplot(plot1, aes(x = time, y = Count, color = Compartment)) +
  geom_line(linewidth = 0.5) +      # use linewidth instead of size
  geom_point(size = 0.5) +            # points still use size
  labs(
    title = "Compartment Trends Over Time",
    x = "Time",
    y = "Number of Individuals",
    color = "Compartment"
  ) +
  theme_minimal()



# question2 ---------------------------------------------------------------

#############intervention- reduce biting rate by 60% ####################
# Parameters 
# -------------------------
#update the paramters to show the effect of the vector intervention
biting = 0.3 * (1-0.60)  #reduce biting rate by 60%
seeking = 0.1
infectivity = 0.45
alpha_vc = biting * seeking * infectivity
k = 8 # mosquito to human ratio
sigma = 0.14  #rate from exposed to infection

params_vec_int <- list(
  alpha = alpha_vc,
  sigma = sigma,
  beta  = 0.5,
  gamma = 1/25,
  mu_m  = 1/14,
  Nh    = 15000,
  Nm    = k * 15000
)


vector_control_budget <- 50000
cat("Vector control program budget (USD):", vector_control_budget, "\n")
cat("Alpha after vector control:", round(alpha_vc, 4), "\n")
# solve the model with the updated parameter values
out_vec_int <- as.data.frame(ode(y = state0, times = times, func = model_function, parms = params_vec_int))


### plot with the updated vector intervetions model outpus

subplot(
  plot_ly(out_vec_int, x = ~time) %>%
    add_lines(y = ~Sh, name = "S_h") %>%
    add_lines(y = ~Ih, name = "I_h") %>%
    layout(title = "Human popn. with vector intervention"),
  
  plot_ly(out_vec_int, x = ~time) %>%
    add_lines(y = ~Sm, name = "S_m") %>%
    add_lines(y = ~Em, name = "E_m") %>%
    add_lines(y = ~Im, name = "I_m") %>%
    layout(title = "Mosquito popn. with vector intervention"),
  
  nrows = 1
)

#calculating the infections averted of implmenting the vector intervention
infections_averted_humans_vec = out_vec_int$Ih[365] - out$Ih[365]  
infections_averted_mosq_vec = out_vec_int$Im[365] - out$Im[365]  

cat("Infections averted in humans after 1 year:", round(infections_averted_humans_vec,1), "\n")
cat("Infections averted in mosquitoes after 1 year:", round(infections_averted_mosq_vec, 1), "\n")

###############cost per case averted for intervention################
##Cost_per_case_averted=Cases_averted/Total_intervention_cost so ideally, see the cost per case used in the intervention###
# Cost per case averted
cost_per_case <- vector_control_budget / infections_averted_humans_vec

# Display
cat("Vector control (biting rate reduction) results:\n")
cat("Cases averted in humans after 1 year:", round(infections_averted_humans_vec,1), "\n")
cat("Total program cost (USD):", vector_control_budget, "\n")
cat("Cost per case averted (USD):", round(cost_per_case, 2), "\n")







# intervention 3 ----------------------------------------------------------

######
# Parameters 
# -------------------------
#update the paramters to show the effect of both interventions
biting = 0.3*(1-0.60)
seeking = 0.1
infectivity = 0.45
alpha = biting * seeking * infectivity
k = 8 # mosquito to human ratio

params_treat_vec_int <- list(
  alpha     = alpha,      
  beta = 0.5,      
  gamma = 1/25,    
  mu_m  = 1/14,   
  Nh    = 15000,     
  Nm    = 15000*k      
)

# initial state -----------------------------------------------------------

state0 <- c(
  Sh = params$Nh - 25,  
  Ih = 25,
  Th = 0,
  Sm = params$Nm - 0.12*params$Nm,  # 12% infectious mosquitoes
  Em = 0,
  Im = 0.12*params$Nm
)


# Define equations  -------------------------------------------------------

model_function1 <- function(
    time,state,parameters){
  with(as.list(c(parameters,state)),{
    
    #Total population
    Nh= Sh+Ih + Th
    Nm = Sm+ Em + Im
    births <- mu_m*Nm
    tau = (0.75*0.9)
    epsilon = 25 *0.4
    
    #Vector Equations
    
    
    dSm= births - beta*(Ih/Nh)*Sm - mu_m*Sm
    
    dEm= beta*(Ih/Nh)*Sm - mu_m*Em - Em*sigma
    
    dIm= Em*sigma - mu_m*Im
    
    
    
    #Human equations
    
    dSh= -(alpha*(Im/Nh)*Sh) + gamma*Ih
    
    dIh= (alpha*(Im/Nh)*Sh) - gamma*Ih
    
    dTh= tau*Ih - epsilon*Th
    
    
    output <- c(dSh,dIh,dTh,dSm,dEm,dIm)
    list(output)
  })
}




# solve the model with the updated parameter values
out_treat_vec_int <- as.data.frame(ode(y = state0, times = times, func = model_function1, parms = params_treat_vec_int))


### plot with the updated both vector and treatment interventions model outputs

subplot(
  plot_ly(out_treat_vec_int, x = ~time) %>%
    add_lines(y = ~Sh, name = "S_h") %>%
    add_lines(y = ~Ih, name = "I_h") %>%
    add_lines(y = ~Th, name = "T_h") %>%
    layout(title = "Human popn. with  both interventions"),
  
  plot_ly(out_treat_vec_int, x = ~time) %>%
    add_lines(y = ~Sm, name = "S_m") %>%
    add_lines(y = ~Em, name = "E_m") %>%
    add_lines(y = ~Im, name = "I_m") %>%
    layout(title = "Mosquito popn. with both interventions"),
  
  nrows = 1
)

#calculating the infections averted of implementing both interventions
infections_averted_humans = Out$Ih[365] - out_treat_vec_int$Ih[365]
infections_averted_mosq = Out$Im[365] - out_treat_vec_int$Im[365]

cat("Infections averted in humans after 1 year:", round(infections_averted_humans), "\n")
cat("Infections averted in mosquitoes after 1 year:", round(infections_averted_mosq), "\n")


###########################3.combined intervention#####################
#update the paramters to show the effect of both interventions
biting = 0.3 * (1-0.60)  #reduce biting rate by 60%
seeking = 0.1
infectivity = 0.45
alpha_vc = biting * seeking * infectivity
k = 8 # mosquito to human ratio
sigma = 0.14  #rate from exposed to infection

###parameters###

params_treat_vec_int <- list(
  alpha = alpha_vc,
  sigma = sigma,
  beta  = 0.5,
  gamma = 1/25,
  mu_m  = 1/14,
  Nh    = 15000,
  Nm    = k * 15000
)


# initial state -----------------------------------------------------------

state0 <- c(
  Sh = params$Nh - 25,  
  Ih = 25,
  Th = 0,
  Sm = params$Nm - 0.12*params$Nm,  # 12% infectious mosquitoes
  Em = 0,
  Im = 0.12*params$Nm
)

#run output
# solve the model with the updated parameter values
out_treat_vec_int <- as.data.frame(ode(y = state0, times = times, func = model_function1, parms = params_treat_vec_int))

##############plot output###
### plot with the updated both vector and treatment interventions model outputs

subplot(
  plot_ly(out_treat_vec_int, x = ~time) %>%
    add_lines(y = ~Sh, name = "S_h") %>%
    add_lines(y = ~Ih, name = "I_h") %>%
    add_lines(y = ~Th, name = "T_h") %>%
    layout(title = "Human popn. with  both interventions"),
  
  plot_ly(out_treat_vec_int, x = ~time) %>%
    add_lines(y = ~Sm, name = "S_m") %>%
    add_lines(y = ~Em, name = "E_m") %>%
    add_lines(y = ~Im, name = "I_m") %>%
    layout(title = "Mosquito popn. with both interventions"),
  
  nrows = 1
)

#calculating the infections averted of implementing both interventions
infections_averted_humans_both = Out$Ih[365] - out_treat_vec_int$Ih[365]
infections_averted_mosq_both = Out$Im[365] - out_treat_vec_int$Im[365]

cat("Infections averted in humans after 1 year:", round(infections_averted_humans_both), "\n")
cat("Infections averted in mosquitoes after 1 year:", round(infections_averted_mosq_both), "\n")








