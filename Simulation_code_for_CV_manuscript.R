# Load the libraries

library(boot)
library(groupdata2)
library(dplyr)
library(DIFtree)
library(cvms)
library(readxl)
library(openxlsx)
library(caTools)
library(tidyverse)
library(mice)
library(caret)
library(pROC)
library(binom)

# The code below corresponds to the simulation condition with 6 items, sample size = 400, and DIF effect size = 2.0

##---Data Generation with 2-Parameter Logistic Regression Model---##
detectDIF<-function(sample_size, item_length, seed){
  set.seed(seed)
  
  resp2 <- matrix(0, sample_size, item_length+1)
  rand_p <- matrix(0, sample_size, item_length)
  corr_p <- matrix(0, sample_size, item_length)
  
  resp2 <- as.data.frame(resp2)
  rand_p <- as.data.frame(rand_p)
  corr_p <- as.data.frame(corr_p)
  
  abil<-rnorm(sample_size,0,1)
  itm_a<-runif(item_length,1,2.5)
  itm_b<-rnorm(item_length,0,1)
  abil<-as.data.frame(abil)
  itm_a<-as.data.frame(itm_a)
  itm_b<-as.data.frame(itm_b)
  
  
  Test<-rep(1,sample_size)
  G1<-c(rep(1,sample_size/2),rep(2,sample_size/2))
  G2<-rep(c(rep(1,sample_size/4),rep(2,sample_size/4)),2)
  G3<-rep(c(rep(1,sample_size/8),rep(2,sample_size/8)),2)
  G4<-c(rep(1,0.70*sample_size),rep(2,0.30*sample_size))
  G5<-rbinom(sample_size,size=1, prob = 0.45) #here p is the success probability and here G5 is generated from a bernouli distribution
  
  
  Test<-as.data.frame(Test)
  G1<-as.data.frame(G1)
  G2<-as.data.frame(G2)
  G3<-as.data.frame(G3)
  G4<-as.data.frame(G4)
  G5<-as.data.frame(G5)
  
  
  Info_set<-cbind(Test,G1,G2,G3,G4,G5)
  row_ids_G1 <- which(Info_set$G1 == 2)
  row_ids_G2 <- which(Info_set$G2 == 2)
  row_ids_G3 <- which(Info_set$G3 == 2)
  
  for (i in 1:sample_size) {
    for (j in 1:item_length) {
      rand_p[i, j] = runif(1, 0, 1)
      corr_p[i, j] = (1/(1+exp(-itm_a[j, 1]*(abil[i, 1] - itm_b[j, 1]))))
      if (i %in% c(row_ids_G1,row_ids_G2,row_ids_G3) & j == 1) {
        corr_p[i, j] = (1/(1+exp(-itm_a[j, 1]*(abil[i, 1] - itm_b[j, 1] - 2))))
      } 
      if (i %in% c(row_ids_G2,row_ids_G3) & j == 3) {
        corr_p[i, j] = (1/(1+exp(-itm_a[j, 1]*(abil[i, 1] - itm_b[j, 1] - 2))))
      }   
      if (i %in% c(row_ids_G3) & j == 5) {
        corr_p[i, j] = (1/(1+exp(-itm_a[j, 1]*(abil[i, 1] - itm_b[j, 1] - 2))))
      } 
      resp2[i, j] = ifelse(rand_p[i, j] < corr_p[i, j], 1, 0)
    }
  }
  
  resp2 <- resp2 %>% mutate(Total = select(., V1:V6) %>% rowSums(na.rm = TRUE))
  
  sim_set2 <- cbind(Info_set, resp2)
  
  head(sim_set2)
  
  #new_data_train<-fold(sim_set2, 5)
  return(sim_set2)
  #crossvalidate(new_data_train,k=5)
  
}

## --- R recursive tree function to generate item responses from the IFT model --- ##
# NOTE: This code is being published on CRAN in the package "IFTPredictor"
# and the package function can be used instead of this custom function.
branch_equation_generator <- function(node_number, split_rows, leaf_node_numbers, leaf_node_coefficients) {
  generate_equation_part <- function(node_number, split_conditions) {
    if (node_number %in% leaf_node_numbers) {
      leaf_coefficient <- as.numeric(leaf_node_coefficients[as.character(node_number)])
      condition_string <- paste(split_conditions, collapse = " * ")
      leaf_equation <- paste0("(", leaf_coefficient, " * ", condition_string, ")")
      return(leaf_equation)
    } else {
      current_split <- split_rows[split_rows$number == node_number, ]
      if (nrow(current_split) == 0) {
        return("No split found")
      }
      left_node_number <- current_split$left
      right_node_number <- current_split$right
      split_variable_name <- current_split$variable
      split_threshold <- current_split$threshold
      
      # Add current split condition for the left and right nodes
      left_conditions <- c(split_conditions, paste0("(test_set[['", split_variable_name, "']] <= ", split_threshold, ")"))
      right_conditions <- c(split_conditions, paste0("(test_set[['", split_variable_name, "']] > ", split_threshold, ")"))
      
      # Recursively generate equations for the left and right branches
      left_equation <- generate_equation_part(left_node_number, left_conditions)
      right_equation <- generate_equation_part(right_node_number, right_conditions)
      
      return(paste0(left_equation, " + ", right_equation))
    }
  }
  
  final_equation <- generate_equation_part(node_number, split_conditions = list())
  return(final_equation)
}

# Number of datasets and folds
num_datasets <- 500  # number of simulated datasets (iterations)

# Generate a vector of seeds for reproducible random dataset generation
simseed <- sample.int(n = 10000, size = num_datasets)

# Number of folds for k-fold cross-validation (set k here)
num_folds <- 2  # change this value to use a different k in k-fold CV

# Specify the proportion of data points in the training sample for holdout CV
proportion <-0.8

# Initalize lists to store results
splits <- list() 

performance <- list()

# Counter to track the number of simulation errors
error_count <- 0  

###################################
##---Application of without CV--###
###################################
without_CV<-function(data)
{
  
  metrics_list<-list()
  splits_list<-list()
  
  set.seed(1234)
  
  Y6= as.matrix(data[,c("V1","V2","V3","V4","V5","V6")]) 
  X3<-data%>%
    dplyr::select(G1,G2,G3,G4,G5)  
  X3 = data.frame(X3) ; ncol(X3)
  
  
  model<-DIFtree(Y=Y6, X=X3, model="Logistic",type="udif", alpha=.05, nperm=10, trace=TRUE)
  
  
  splits<-model$splits
  betas <- model$coefficients$betas
  gammas_nodif <- model$coefficients$gammas_nodif
  gammas_dif <- model$coefficients$gammas_dif
  
  data$total_score<-rowSums(data[,c("V1","V2","V3","V4","V5","V6")])
  
  
  # Initialize the columns
  for (i in seq_along(betas)) {
    data[[paste0("n", i)]] <- NA
    data[[paste0("p", i)]] <- NA
    data[[paste0("I", i)]] <- NA
  }
  
  # Loop over the betas: Iterating over all items regardless of DIF or No DIF items
  for (i in seq_along(betas)) {
    
    # Selecting a single beta coefficient- All DIF and Non DIF items have a beta
    beta_coefficient <- model$coefficients$betas[[i]]
    
    # Creating the first part of the equation with beta
    # This first part of the equation is multiplying the beta coefficient with each individual's total item response score 
    equation_part1 <- paste0("(", beta_coefficient, " * data[['total_score']])")
    
    if (i %in% names(gammas_dif)) {
      
      # Extracting the set of leaf node numbers
      leaf_node_names <- names(model$coefficients$gammas_dif[[as.character(i)]])
      leaf_node_numbers <- as.numeric(leaf_node_names)
      
      # Extracting the set of leaf node coefficients for the current item 
      leaf_node_coefficients <- model$coefficients$gammas_dif[[as.character(i)]]
      
      # Filter splits for the current item
      split_rows <- filter(splits, item == i)
      split_rows_sorted <- split_rows[order(split_rows$number),]
      
      equation_part2 <- branch_equation_generator(1, split_rows_sorted, leaf_node_numbers, leaf_node_coefficients)
      full_equation <- paste0(equation_part1, " + ", equation_part2)
      
    } else {
      gamma_nodif <- gammas_nodif[[paste0("gamma", i)]]
      full_equation <- paste0(equation_part1, gamma_nodif)
    }
    
    # Use eval and parse to generate values for the new columns
    data[[paste0("n", i)]] <- eval(parse(text = full_equation))
    data[[paste0("p", i)]] <- exp(data[[paste0("n", i)]]) / (1 + exp(data[[paste0("n", i)]]))
    data[[paste0("I", i)]] <- ifelse(data[[paste0("p", i)]] >= 0.5, 1, 0)
    
  }
  
  data<-data%>%
    ungroup()%>%
    dplyr::select("V1","V2","V3","V4","V5","V6",
                  "n1","n2","n3","n4","n5","n6",
                  "p1", "p2", "p3", "p4", "p5", "p6",
                  "I1", "I2", "I3", "I4", "I5", "I6")
  
  
  ##--Brier scores--##  
  data <- data %>% #TODO: change according to number of items
    mutate(
      BS1 = (V1 - p1) ^ 2,
      BS2 = (V2 - p2) ^ 2,
      BS3 = (V3 - p3) ^ 2,
      BS4 = (V4 - p4) ^ 2,
      BS5 = (V5 - p5) ^ 2,
      BS6 = (V6 - p6) ^ 2,
    )
  
  # Ensure the data frame columns are factors
  col_names <- c(
    "V1","V2","V3","V4","V5","V6",
    "I1", "I2", "I3", "I4", "I5", "I6"
  )
  data[, col_names] <- lapply(data[, col_names], factor)
  
  # Loop over each item from V1 to V6
  m<-6 #TODO: change according to number of items
  for (i in 1:m) {
    obs_column <- paste0("V", i)
    predicted_column <- paste0("I", i)
    brier_score_column <- paste0("BS", i)
    
    # Ensure both columns have the same levels
    levels_combined <- union(levels(factor(data[[obs_column]])), levels(factor(data[[predicted_column]])))
    obs <- factor(data[[obs_column]], levels = levels_combined)
    predicted <- factor(data[[predicted_column]], levels = levels_combined)
    
    # Calculate confusion matrix and metrics
    cm <- confusionMatrix(predicted, obs)
    
    #cm <- confusionMatrix(factor(test_set[[predicted_column]]), factor(test_set[[obs_column]]))
    TP <- cm$table[2, 2]
    TN <- cm$table[1, 1]
    FP <- cm$table[1, 2]
    FN <- cm$table[2, 1]
    
    # Calculate sensitivity
    sensitivity <- TP / (TP + FN)
    sensitivity_ci <- binom.confint(TP, TP + FN, conf.level = 0.95, method = "exact")
    sensitivity_ci_lower <- sensitivity_ci$lower
    sensitivity_ci_upper <- sensitivity_ci$upper
    
    # Calculate specificity
    specificity <- TN / (TN + FP)
    specificity_ci <- binom.confint(TN, TN + FP, conf.level = 0.95, method = "exact")
    specificity_ci_lower <- specificity_ci$lower
    specificity_ci_upper <- specificity_ci$upper
    
    # Calculate ROC AUC and confidence interval
    obs_n <- as.numeric(as.character(obs))
    predicted_n <- as.numeric(as.character(predicted))
    
    roc_curve <- roc(obs_n, predicted_n)
    roc_auc <- auc(roc_curve)
    roc_ci <- ci(roc_curve)
    roc_ci_lower <- as.numeric(roc_ci[1])
    roc_ci_upper <- as.numeric(roc_ci[3])
    
    # Calculate Brier score
    brier_score <- mean(data[[brier_score_column]])
    
    # Calculate accuracy
    accuracy = cm$overall[[1]]
    accuracy_ci_lower = cm$overall[[3]]
    accuracy_ci_upper = cm$overall[[4]]
    
    # Calculate MSE
    MSE = 1-accuracy
    MSE_ci_lower = 1-accuracy_ci_upper
    MSE_ci_upper = 1-accuracy_ci_lower
    
    
    # Store metrics in a list with dataset and fold identifiers
    metrics_list[[length(metrics_list) + 1]] <- c(
      Dataset = unique(data$Test),  # assuming Test column indicates dataset number
      Item = paste0("V", i),
      Accuracy = accuracy,
      Accuracy_LL = accuracy_ci_lower,
      Accuracy_UL =  accuracy_ci_upper,
      MSE = MSE,
      MSE_LL = MSE_ci_lower,
      MSE_UL = MSE_ci_upper,
      Sensitivity =sensitivity,
      Sensitivity_LL = sensitivity_ci_lower,
      Sensitivity_UL = sensitivity_ci_upper,
      Specificity = specificity,
      Specificity_LL = specificity_ci_lower,
      Specificity_UL = specificity_ci_upper,
      ROC = roc_auc,
      ROC_LL = roc_ci_lower,
      ROC_UL = roc_ci_upper,
      Brier_Score = brier_score
      # Add more metrics as needed
    )
    
    
  }
  # Store metrics in a list with dataset and fold identifiers
  splits_list[[length(splits_list) + 1]] <- data.frame(
    splits
  )
  
  combined_metrics <- do.call(rbind, metrics_list)
  combined_splits<-do.call(rbind, splits_list)
  return(list(metrics = combined_metrics, splits = combined_splits))  # return a data frame of all metrics
}  

# Run without CV for 500 iterations
for (i in 1:num_datasets) {
  repeat {
    # Generate the dataset
    simulated_data <- detectDIF(sample_size = 400, item_length = 6, seed = simseed[i])
    
    
    # Try cross-validation, catch any errors
    result <- tryCatch({
      metrics <- without_CV(simulated_data)
      performance[[i]] <- cbind(metrics$metrics, Dataset = i)
      splits[[i]] <- cbind(metrics$splits, Dataset = i)
      TRUE  # Indicate success
    }, error = function(e) {
      message("Error encountered: ", e$message)
      error_count <<- error_count + 1  # Increment error counter
      FALSE  # Indicate failure
    })
    
    # If successful, break the loop and move to the next dataset
    if (result) {
      break
    } else {
      message("Regenerating dataset for iteration ", i, " due to error.")
      # Generate a new seed for the next attempt
      simseed[i] <- sample.int(n = 1000, size = 1)
    }
  }
}

##################################
##---Application of k-fold CV--###
##################################

crossvalidate<-function(data, k) {
  
  metrics_list<-list()
  splits_list<-list()
  
  for (fold in 1:k) {
    
    training_set<- data[data$.folds !=fold,]
    training_set<-as.data.frame(training_set)
    test_set<-data[data$.folds == fold,]
    
    Y6_train = as.matrix(training_set[,c("V1","V2","V3","V4","V5","V6")]) 
    Y6_train = as.matrix(Y6_train)
    X3_train<-training_set%>%
      select(G1,G2,G3,G4,G5) 
    X3_train = data.frame(X3_train) ; ncol(X3_train)
    
    
    model_train<-DIFtree(Y=Y6_train, X=X3_train, model="Logistic",type="udif", alpha=.05, nperm=100, trace=TRUE)
    
    
    splits<-model_train$splits
    betas <- model_train$coefficients$betas
    gammas_nodif <- model_train$coefficients$gammas_nodif
    gammas_dif <- model_train$coefficients$gammas_dif
    
    test_set$total_score<-rowSums(test_set[,c("V1","V2","V3","V4","V5","V6")])#TODO: specify the columns to take row sum
    
    
    # Initialize the columns
    for (i in seq_along(betas)) {
      test_set[[paste0("n", i)]] <- NA
      test_set[[paste0("p", i)]] <- NA
      test_set[[paste0("I", i)]] <- NA
    }
    
    # Loop over the betas: Iterating over all items regardless of DIF or No DIF items
    for (i in seq_along(betas)) {
      
      # Selecting a single beta coefficient- All DIF and Non DIF items have a beta
      beta_coefficient <- model_train$coefficients$betas[[i]]
      
      # Creating the first part of the equation with beta
      # This first part of the equation is multiplying the beta coefficient with each individual's total item response score 
      equation_part1 <- paste0("(", beta_coefficient, " * test_set[['total_score']])")
      
      if (i %in% names(gammas_dif)) {
        
        # Extracting the set of leaf node numbers
        leaf_node_names <- names(model_train$coefficients$gammas_dif[[as.character(i)]])
        leaf_node_numbers <- as.numeric(leaf_node_names)
        
        # Extracting the set of leaf node coefficients for the current item 
        leaf_node_coefficients <- model_train$coefficients$gammas_dif[[as.character(i)]]
        
        # Filter splits for the current item
        split_rows <- filter(splits, item == i)
        split_rows_sorted <- split_rows[order(split_rows$number),]
        
        equation_part2 <- branch_equation_generator(1, split_rows_sorted, leaf_node_numbers, leaf_node_coefficients)
        full_equation <- paste0(equation_part1, " + ", equation_part2)
        
      } else {
        gamma_nodif <- gammas_nodif[[paste0("gamma", i)]]
        full_equation <- paste0(equation_part1, gamma_nodif)
      }
      
      # Use eval and parse to generate values for the new columns
      test_set[[paste0("n", i)]] <- eval(parse(text = full_equation))
      test_set[[paste0("p", i)]] <- exp(test_set[[paste0("n", i)]]) / (1 + exp(test_set[[paste0("n", i)]]))
      test_set[[paste0("I", i)]] <- ifelse(test_set[[paste0("p", i)]] >= 0.5, 1, 0)
      
    }
    
    test_set<-test_set%>%
      ungroup()%>%
      select("V1","V2","V3","V4","V5","V6",
             "n1","n2","n3","n4","n5","n6",
             "p1", "p2", "p3", "p4", "p5", "p6",
             "I1", "I2", "I3", "I4", "I5", "I6")
    
    
    ##--Brier scores--##  
    test_set <- test_set %>% #TODO: change according to number of items
      mutate(
        BS1 = (V1 - p1) ^ 2,
        BS2 = (V2 - p2) ^ 2,
        BS3 = (V3 - p3) ^ 2,
        BS4 = (V4 - p4) ^ 2,
        BS5 = (V5 - p5) ^ 2,
        BS6 = (V6 - p6) ^ 2,
      )
    
    # Ensure the data frame columns are factors
    col_names <- c(
      "V1","V2","V3","V4","V5","V6",
      "I1", "I2", "I3", "I4", "I5", "I6"
    )
    test_set[, col_names] <- lapply(test_set[, col_names], factor)
    
    # Loop over each item from V1 to V6
    m<-6
    for (i in 1:m) {
      obs_column <- paste0("V", i)
      predicted_column <- paste0("I", i)
      brier_score_column <- paste0("BS", i)
      
      # Ensure both columns have the same levels
      levels_combined <- union(levels(factor(test_set[[obs_column]])), levels(factor(test_set[[predicted_column]])))
      obs <- factor(test_set[[obs_column]], levels = levels_combined)
      predicted <- factor(test_set[[predicted_column]], levels = levels_combined)
      
      # Calculate confusion matrix and metrics
      cm <- confusionMatrix(predicted, obs)
      
      #cm <- confusionMatrix(factor(test_set[[predicted_column]]), factor(test_set[[obs_column]]))
      TP <- cm$table[2, 2]
      TN <- cm$table[1, 1]
      FP <- cm$table[1, 2]
      FN <- cm$table[2, 1]
      
      # Calculate sensitivity
      sensitivity <- TP / (TP + FN)
      sensitivity_ci <- binom.confint(TP, TP + FN, conf.level = 0.95, method = "exact")
      sensitivity_ci_lower <- sensitivity_ci$lower
      sensitivity_ci_upper <- sensitivity_ci$upper
      
      # Calculate specificity
      specificity <- TN / (TN + FP)
      specificity_ci <- binom.confint(TN, TN + FP, conf.level = 0.95, method = "exact")
      specificity_ci_lower <- specificity_ci$lower
      specificity_ci_upper <- specificity_ci$upper
      
      # Calculate ROC AUC and confidence interval
      obs_n <- as.numeric(as.character(obs))
      predicted_n <- as.numeric(as.character(predicted))
      
      roc_curve <- roc(obs_n, predicted_n)
      roc_auc <- auc(roc_curve)
      roc_ci <- ci(roc_curve)
      roc_ci_lower <- as.numeric(roc_ci[1])
      roc_ci_upper <- as.numeric(roc_ci[3])
      
      # Calculate Brier score
      brier_score <- mean(test_set[[brier_score_column]])
      
      # Calculate accuracy
      accuracy = cm$overall[[1]]
      accuracy_ci_lower = cm$overall[[3]]
      accuracy_ci_upper = cm$overall[[4]]
      
      # Calculate MSE
      MSE = 1-accuracy
      MSE_ci_lower = 1-accuracy_ci_upper
      MSE_ci_upper = 1-accuracy_ci_lower
      
      
      # Store metrics in a list with dataset and fold identifiers
      metrics_list[[length(metrics_list) + 1]] <- c(
        Dataset = unique(test_set$Test),  # assuming Test column indicates dataset number
        Fold = fold,
        Item = paste0("V", i),
        Accuracy = accuracy,
        Accuracy_LL = accuracy_ci_lower,
        Accuracy_UL =  accuracy_ci_upper,
        MSE = MSE,
        MSE_LL = MSE_ci_lower,
        MSE_UL = MSE_ci_upper,
        Sensitivity =sensitivity,
        Sensitivity_LL = sensitivity_ci_lower,
        Sensitivity_UL = sensitivity_ci_upper,
        Specificity = specificity,
        Specificity_LL = specificity_ci_lower,
        Specificity_UL = specificity_ci_upper,
        ROC = roc_auc,
        ROC_LL = roc_ci_lower,
        ROC_UL = roc_ci_upper,
        Brier_Score = brier_score
        # Add more metrics as needed
      )
      
    }
    # Store metrics in a list with dataset and fold identifiers
    splits_list[[length(splits_list) + 1]] <- data.frame(
      Fold = fold,
      splits
    )
  }  
  combined_metrics <- do.call(rbind, metrics_list)
  combined_splits<-do.call(rbind, splits_list)
  return(list(metrics = combined_metrics, splits = combined_splits))  # return a data frame of all metrics
}

# Run cross-validation for 500 iterations
for (i in 1:num_datasets) {
  repeat {
    # Generate the dataset
    simulated_data <- detectDIF(sample_size = 400, item_length = 6, seed = simseed[i])
    
    # Create stratified folds based on the binary response variables
    folds <- createFolds(simulated_data$Total, k = num_folds, list = TRUE, returnTrain = FALSE)
    
    # Assign fold IDs to the dataset
    simulated_data$.folds <- NA
    for (l in 1:length(folds)) {
      simulated_data$.folds[folds[[l]]] <- l
    }
    
    # Try cross-validation, catch any errors
    result <- tryCatch({
      metrics <- crossvalidate(simulated_data, num_folds)
      performance[[i]] <- cbind(metrics$metrics, Dataset = i)
      splits[[i]] <- cbind(metrics$splits, Dataset = i)
      TRUE  # Indicate success
    }, error = function(e) {
      message("Error encountered: ", e$message)
      error_count <<- error_count + 1  # Increment error counter
      FALSE  # Indicate failure
    })
    
    # If successful, break the loop and move to the next dataset
    if (result) {
      break
    } else {
      message("Regenerating dataset for iteration ", i, " due to error.")
      # Generate a new seed for the next attempt
      simseed[i] <- sample.int(n = 10000, size = 1)
    }
  }
}

##################################
##---Application of holdout CV--##
##################################

Holdout_CV<-function(data,proportion)
{
  
  metrics_list<-list()
  splits_list<-list()
  
  set.seed(1234)
  to_take<-floor(proportion*nrow(data)) #proportion as a decimal number
  train_idx<-sample(seq_len(nrow(data)),size = to_take)
  training_set<-data[train_idx, ]
  test_set<-data[-train_idx, ]
  
  Y6_train = as.matrix(training_set[,c("V1","V2","V3","V4","V5","V6")]) 
  X3_train<-training_set%>%
    select(G1,G2,G3,G4,G5)  
  X3_train = data.frame(X3_train) ; ncol(X3_train)
  
  
  model_train<-DIFtree(Y=Y6_train, X=X3_train, model="Logistic",type="udif", alpha=.05, nperm=100, trace=TRUE)
  
  
  splits<-model_train$splits
  betas <- model_train$coefficients$betas
  gammas_nodif <- model_train$coefficients$gammas_nodif
  gammas_dif <- model_train$coefficients$gammas_dif
  
  test_set$total_score<-rowSums(test_set[,c("V1","V2","V3","V4","V5","V6")])
  
  
  # Initialize the columns
  for (i in seq_along(betas)) {
    test_set[[paste0("n", i)]] <- NA
    test_set[[paste0("p", i)]] <- NA
    test_set[[paste0("I", i)]] <- NA
  }
  
  # Loop over the betas: Iterating over all items regardless of DIF or No DIF items
  for (i in seq_along(betas)) {
    
    # Selecting a single beta coefficient- All DIF and Non DIF items have a beta
    beta_coefficient <- model_train$coefficients$betas[[i]]
    
    # Creating the first part of the equation with beta
    # This first part of the equation is multiplying the beta coefficient with each individual's total item response score 
    equation_part1 <- paste0("(", beta_coefficient, " * test_set[['total_score']])")
    
    if (i %in% names(gammas_dif)) {
      
      # Extracting the set of leaf node numbers
      leaf_node_names <- names(model_train$coefficients$gammas_dif[[as.character(i)]])
      leaf_node_numbers <- as.numeric(leaf_node_names)
      
      # Extracting the set of leaf node coefficients for the current item 
      leaf_node_coefficients <- model_train$coefficients$gammas_dif[[as.character(i)]]
      
      # Filter splits for the current item
      split_rows <- filter(splits, item == i)
      split_rows_sorted <- split_rows[order(split_rows$number),]
      
      equation_part2 <- branch_equation_generator(1, split_rows_sorted, leaf_node_numbers, leaf_node_coefficients)
      full_equation <- paste0(equation_part1, " + ", equation_part2)
      
    } else {
      gamma_nodif <- gammas_nodif[[paste0("gamma", i)]]
      full_equation <- paste0(equation_part1, gamma_nodif)
    }
    
    # Use eval and parse to generate values for the new columns
    test_set[[paste0("n", i)]] <- eval(parse(text = full_equation))
    test_set[[paste0("p", i)]] <- exp(test_set[[paste0("n", i)]]) / (1 + exp(test_set[[paste0("n", i)]]))
    test_set[[paste0("I", i)]] <- ifelse(test_set[[paste0("p", i)]] >= 0.5, 1, 0)
    
  }
  
  test_set<-test_set%>%
    ungroup()%>%
    select("V1","V2","V3","V4","V5","V6",
           "n1","n2","n3","n4","n5","n6",
           "p1", "p2", "p3", "p4", "p5", "p6",
           "I1", "I2", "I3", "I4", "I5", "I6")
  
  
  ##--Brier scores--##  
  test_set <- test_set %>% #TODO: change according to number of items
    mutate(
      BS1 = (V1 - p1) ^ 2,
      BS2 = (V2 - p2) ^ 2,
      BS3 = (V3 - p3) ^ 2,
      BS4 = (V4 - p4) ^ 2,
      BS5 = (V5 - p5) ^ 2,
      BS6 = (V6 - p6) ^ 2,
    )
  
  # Ensure the data frame columns are factors
  col_names <- c(
    "V1","V2","V3","V4","V5","V6",
    "I1", "I2", "I3", "I4", "I5", "I6"
  )
  test_set[, col_names] <- lapply(test_set[, col_names], factor)
  
  # Loop over each item from V1 to V6
  m<-6 #TODO: change according to number of items
  for (i in 1:m) {
    obs_column <- paste0("V", i)
    predicted_column <- paste0("I", i)
    brier_score_column <- paste0("BS", i)
    
    # Ensure both columns have the same levels
    levels_combined <- union(levels(factor(test_set[[obs_column]])), levels(factor(test_set[[predicted_column]])))
    obs <- factor(test_set[[obs_column]], levels = levels_combined)
    predicted <- factor(test_set[[predicted_column]], levels = levels_combined)
    
    # Calculate confusion matrix and metrics
    cm <- confusionMatrix(predicted, obs)
    
    #cm <- confusionMatrix(factor(test_set[[predicted_column]]), factor(test_set[[obs_column]]))
    TP <- cm$table[2, 2]
    TN <- cm$table[1, 1]
    FP <- cm$table[1, 2]
    FN <- cm$table[2, 1]
    
    # Calculate sensitivity
    sensitivity <- TP / (TP + FN)
    sensitivity_ci <- binom.confint(TP, TP + FN, conf.level = 0.95, method = "exact")
    sensitivity_ci_lower <- sensitivity_ci$lower
    sensitivity_ci_upper <- sensitivity_ci$upper
    
    # Calculate specificity
    specificity <- TN / (TN + FP)
    specificity_ci <- binom.confint(TN, TN + FP, conf.level = 0.95, method = "exact")
    specificity_ci_lower <- specificity_ci$lower
    specificity_ci_upper <- specificity_ci$upper
    
    # Calculate ROC AUC and confidence interval
    obs_n <- as.numeric(as.character(obs))
    predicted_n <- as.numeric(as.character(predicted))
    
    roc_curve <- roc(obs_n, predicted_n)
    roc_auc <- auc(roc_curve)
    roc_ci <- ci(roc_curve)
    roc_ci_lower <- as.numeric(roc_ci[1])
    roc_ci_upper <- as.numeric(roc_ci[3])
    
    # Calculate Brier score
    brier_score <- mean(test_set[[brier_score_column]])
    
    # Calculate accuracy
    accuracy = cm$overall[[1]]
    accuracy_ci_lower = cm$overall[[3]]
    accuracy_ci_upper = cm$overall[[4]]
    
    # Calculate MSE
    MSE = 1-accuracy
    MSE_ci_lower = 1-accuracy_ci_upper
    MSE_ci_upper = 1-accuracy_ci_lower
    
    
    # Store metrics in a list with dataset and fold identifiers
    metrics_list[[length(metrics_list) + 1]] <- c(
      Dataset = unique(test_set$Test),  # assuming Test column indicates dataset number
      Item = paste0("V", i),
      Accuracy = accuracy,
      Accuracy_LL = accuracy_ci_lower,
      Accuracy_UL =  accuracy_ci_upper,
      MSE = MSE,
      MSE_LL = MSE_ci_lower,
      MSE_UL = MSE_ci_upper,
      Sensitivity =sensitivity,
      Sensitivity_LL = sensitivity_ci_lower,
      Sensitivity_UL = sensitivity_ci_upper,
      Specificity = specificity,
      Specificity_LL = specificity_ci_lower,
      Specificity_UL = specificity_ci_upper,
      ROC = roc_auc,
      ROC_LL = roc_ci_lower,
      ROC_UL = roc_ci_upper,
      Brier_Score = brier_score
      # Add more metrics as needed
    )
    
    
  }
  # Store metrics in a list with dataset and fold identifiers
  splits_list[[length(splits_list) + 1]] <- data.frame(
    splits
  )
  
  combined_metrics <- do.call(rbind, metrics_list)
  combined_splits<-do.call(rbind, splits_list)
  return(list(metrics = combined_metrics, splits = combined_splits))  # return a data frame of all metrics
}  

# Run holdout CV for 500 iterations
for (i in 1:num_datasets) {
  repeat {
    # Generate the dataset
    simulated_data <- detectDIF(sample_size = 400, item_length = 6, seed = simseed[i])
    
    
    # Try cross-validation, catch any errors
    result <- tryCatch({
      metrics <- Holdout_CV(simulated_data, proportion)
      performance[[i]] <- cbind(metrics$metrics, Dataset = i)
      splits[[i]] <- cbind(metrics$splits, Dataset = i)
      TRUE  # Indicate success
    }, error = function(e) {
      message("Error encountered: ", e$message)
      error_count <<- error_count + 1  # Increment error counter
      FALSE  # Indicate failure
    })
    
    # If successful, break the loop and move to the next dataset
    if (result) {
      break
    } else {
      message("Regenerating dataset for iteration ", i, " due to error.")
      # Generate a new seed for the next attempt
      simseed[i] <- sample.int(n = 10000, size = 1)
    }
  }
}
