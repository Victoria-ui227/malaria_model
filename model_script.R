########################to keep the mosquito population constant we are using same birth and death rates i.e., population dynamics.#########
# load libraries ----------------------------------------------------------

pacman::p_load(
  tidyverse,
  deSolve,
  plotly,
  pracma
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

state1 <- c(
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
Out <- as.data.frame(ode(y = state1, times = times, func = model_function, parms = params))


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
    layout(title = "Compartment trends"),
  
  nrows = 1
)


# prevalence --------------------------------------------------------------


Nh <- params$Nh
final_day <- 365 
Ih_final <- Out$Ih[Out$time == final_day] 
prevalence_final <- (Ih_final / Nh) * 100 
prevalence_final




# Print the result 

print(paste("The prevalence of the disease at the end of the 365-day simulation is:", round(prevalence_final, 2))) 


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
out_vec_int <- as.data.frame(ode(y = state1, times = times, func = model_function, parms = params_vec_int))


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
    layout(title = "Compartment trends over time"),
  
  nrows = 1
)

#calculating the infections averted of implmenting the vector intervention
infections_averted_humans_vec = Out$Ih[365]  - out_vec_int$Ih[365]  
infections_averted_mosq_vec = Out$Im[365] - out_vec_int$Im[365]  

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
#update the paramters to show the effect of treatment
biting = 0.3
seeking = 0.1
infectivity = 0.45
alpha = biting * seeking * infectivity
k = 8 # mosquito to human ratio

params_treat <- list(
  alpha     = alpha,      
  beta = 0.5,      
  gamma = 1/25,
  tau = 0.064, # new gamma, recovery rate for treated persons 
  sigma = 1/7,
  mu_m  = 1/14,   
  Nh    = 15000,     
  Nm    = 15000*k      
)

# initial state -----------------------------------------------------------

state0 <- c(
  Sh = params_treat$Nh - 25,  
  Iu = 6,
  It = 19,
  Sm = params_treat$Nm - 0.12*params_treat$Nm,  # 12% infectious mosquitoes
  Em = 0,
  Im = 0.12*params_treat$Nm
)


# Define equations  -------------------------------------------------------

model_function1 <- function(
    time,state,parameters){
  with(as.list(c(parameters,state)),{
    
    #Total population
    Nh= Sh+Iu + It
    Nm = Sm+ Em + Im
    births <- mu_m*Nm
    tau = tau
    
    
    
    #Vector Equations
    
    
    
    dSm = births - beta*((Iu + It)/Nh)*Sm - mu_m*Sm
    
    dEm = beta*((Iu + It)/Nh)*Sm - mu_m*Em - Em*sigma
    
    
    dIm= Em*sigma - mu_m*Im
    
    
    
    #Human equations
    
    dSh= -(alpha*(Im/Nh)*Sh) + gamma*Iu + tau*It
    
    dIu= 0.25*(alpha*(Im/Nh)*Sh) - gamma*Iu
    
    dIt= 0.75*(alpha*(Im/Nh)*Sh) - tau*It
    
    
    output <- c(dSh,dIu,dIt,dSm,dEm,dIm)
    list(output)
  })
}




# solve the model with the updated parameter values
out_treat <- as.data.frame(ode(y = state0, times = times, func = model_function1, parms = params_treat))


# cost for treatment ------------------------------------------------------

# Recalculate flows to track number treated
flows <- with(as.list(c(params_treat, state0)), {
  alpha <- params_treat$alpha
  Nh0 <- state0["Sh"] + state0["Iu"] + state0["It"]
  new_It <- 0.75 * alpha * (state0["Im"]/Nh0) * state0["Sh"]
  new_It
})

# From the model output, compute new infections treated each day
out_treat$new_It <- 0.75 * params_treat$alpha * (out_treat$Im / (out_treat$Sh + out_treat$Iu + out_treat$It)) * out_treat$Sh

# Total people treated over simulation horizon
total_treated <- trapz(out_treat$time, out_treat$new_It)   # integrate over time
total_cost <- total_treated * 15   # USD

cat("Total treated infections after 1 year:", round(total_treated, 0), "\n")
cat("Total treatment cost (USD):", round(total_cost, 2), "\n")



### plot with the updated both vector and treatment interventions model outputs

subplot(
  plot_ly(out_treat, x = ~time) %>%
    add_lines(y = ~Sh, name = "S_h") %>%
    add_lines(y = ~Iu, name = "I_u") %>%
    add_lines(y = ~It, name = "I_t") %>%
    layout(title = "Human popn. with  both interventions"),
  
  plot_ly(out_treat, x = ~time) %>%
    add_lines(y = ~Sm, name = "S_m") %>%
    add_lines(y = ~Em, name = "E_m") %>%
    add_lines(y = ~Im, name = "I_m") %>%
    layout(title = "Compartment trends over time with treatment"),
  
  nrows = 1
)

#calculating the infections averted of implementing both interventions
infections_averted_humans = Out$Ih[365] - out_treat$It[365]
infections_averted_mosq = Out$Im[365] - out_treat$Im[365]
#infections_averted = (Out$Ih[365]) - (out_treat$Ih[365] + out_treat$Th[365])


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
  tau = 0.064, # new gamma, recovery rate for treated persons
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
  Iu = 6,
  It = 19,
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
    add_lines(y = ~Iu, name = "I_u") %>%
    add_lines(y = ~It, name = "I_t") %>%
    layout(title = "Human popn. with  both interventions"),
  
  plot_ly(out_treat_vec_int, x = ~time) %>%
    add_lines(y = ~Sm, name = "S_m") %>%
    add_lines(y = ~Em, name = "E_m") %>%
    add_lines(y = ~Im, name = "I_m") %>%
    layout(title = "Compartment trends with both interventions"),
  
  nrows = 1
)

#calculating the infections averted of implementing both interventions
infections_averted_humans_both = Out$Ih[365] - out_treat_vec_int$It[365]
infections_averted_mosq_both = Out$Im[365] - out_treat_vec_int$Im[365]

cat("Infections averted in humans after 1 year:", round(infections_averted_humans_both), "\n")
cat("Infections averted in mosquitoes after 1 year:", round(infections_averted_mosq_both), "\n")



# epi curves --------------------------------------------------------------

# ================================
# Combine outputs for comparison
# ================================
Out$Scenario <- "Baseline"
out_vec_int$Scenario <- "Vector Control"
out_treat$Scenario <- "Treatment"
out_treat_vec_int$Scenario <- "Combined"

# standardize column names (for humans, baseline has Ih; treatment has Iu+It)
Out$Infected_H <- Out$Ih
out_vec_int$Infected_H <- out_vec_int$Ih
out_treat$Infected_H <- out_treat$Iu + out_treat$It
out_treat_vec_int$Infected_H <- out_treat_vec_int$Iu + out_treat_vec_int$It

# for mosquitoes
Out$Infected_M <- Out$Im
out_vec_int$Infected_M <- out_vec_int$Im
out_treat$Infected_M <- out_treat$Im
out_treat_vec_int$Infected_M <- out_treat_vec_int$Im

# bind all into one dataframe
df_all <- bind_rows(Out, out_vec_int, out_treat, out_treat_vec_int)

# ================================
# Plot Human Epidemic Curves
# ================================
p_human <- ggplot(df_all, aes(x = time, y = Infected_H, color = Scenario)) +
  geom_line(linewidth = 1) +
  labs(
    title = "Human Epidemic Curves: Baseline vs. Interventions",
    x = "Time (days)",
    y = "Number of Infected Humans"
  ) +
  theme_minimal()

# ================================
# Plot Mosquito Epidemic Curves
# ================================
p_mosq <- ggplot(df_all, aes(x = time, y = Infected_M, color = Scenario)) +
  geom_line(size = 1) +
  labs(
    title = "Mosquito Epidemic Curves: Baseline vs. Interventions",
    x = "Time (days)",
    y = "Number of Infected Mosquitoes"
  ) +
  theme_minimal()

# Display plots
print(p_human)
print(p_mosq)


# cost --------------------------------------------------------------------
#scenari0 1 
infections_averted_humans_vec = Out$Ih[365] - out_vec_int$Ih[365]
vector_control_budget <- 50000
cost_per_case_vec <- vector_control_budget / infections_averted_humans_vec

#scenario2
total_cost <- total_treated * 15
infections_averted_humans_treat <- Out$Ih[365] - (out_treat$Iu[365] + out_treat$It[365])
cost_per_case_treat <- total_cost / infections_averted_humans_treat

#combined interventions 
infections_averted_humans_both <- Out$Ih[365] - (out_treat_vec_int$Iu[365] + out_treat_vec_int$It[365])
total_cost_combined <- vector_control_budget + total_cost
cost_per_case_combined <- total_cost_combined / infections_averted_humans_both

# Print summary
cat("===== Cost-Effectiveness Summary =====\n\n")

cat("1) Vector Control (reduce biting rate by 60%)\n")
cat("Cases averted in humans:", round(infections_averted_humans_vec, 0), "\n")
cat("Total program cost (USD):", round(vector_control_budget, 2), "\n")
cat("Cost per case averted (USD):", round(cost_per_case_vec, 2), "\n\n")

cat("2) Treatment (reduce infectious period by 40%)\n")
cat("Cases averted in humans:", round(infections_averted_humans_treat, 0), "\n")
cat("Total program cost (USD):", round(total_cost, 2), "\n")
cat("Cost per case averted (USD):", round(cost_per_case_treat, 2), "\n\n")

cat("3) Combined Vector Control + Treatment\n")
cat("Cases averted in humans:", round(infections_averted_humans_both, 0), "\n")
cat("Total program cost (USD):", round(total_cost_combined, 2), "\n")
cat("Cost per case averted (USD):", round(cost_per_case_combined, 2), "\n\n")

# Optional interpretation
cat("Interpretation:\n")
cat("Lower cost per case averted indicates better value for money.\n")
cat("Vector control is usually more cost-effective alone, but combined interventions avert the most cases overall.\n")






