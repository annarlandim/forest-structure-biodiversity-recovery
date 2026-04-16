###########
## Utils ##
###########

# Function to transform community matrices into list in iNEXT style:

comm_to_inext <- function(comm_matrix) {
  plots <- comm_matrix$Plot
  mat   <- comm_matrix %>% select(-Plot)
  
  output <- lapply(setNames(seq_along(plots), plots), function(i) {
    vec <- as.numeric(mat[i, ])
    vec[vec > 0]  # iNEXT doesn't use zeros
  })
  # remove plots with no individuals
  output[sapply(output, length) > 0]
}
