#' Check if an object is of class 'fdClass'
#'
#' @param x An object to test.
#' @return Logical; TRUE if the object inherits from class 'fdClass', FALSE otherwise.
#'
#' @examples
#' is.fdClass(fdClass(matrix(rnorm(20), 4)))
#' is.fdClass(matrix(1:4, 2))
#' @export
is.fdClass <- function(x) {
  inherits(x, "fdClass")
}

#' Check if an object is of class 'rdClass'
#'
#' @param x An object to test.
#' @return Logical; TRUE if the object inherits from class 'rdClass', FALSE otherwise.
#'
#' @examples
#' is.rdClass(rdClass(matrix(rnorm(20), 4)))
#' is.rdClass(matrix(1:4, 2))
#' @export
is.rdClass <- function(x) {
  inherits(x, "rdClass")
}

#' Check if an object is of class 'hdClass'
#'
#' @param x An object to test.
#' @return Logical; TRUE if the object inherits from class 'hdClass', FALSE otherwise.
#'
#' @examples
#' is.hdClass(hdClass(list(fdClass(matrix(rnorm(20), 4)), rdClass(matrix(rnorm(8), 4)))))
#' is.hdClass(matrix(1:4, 2))
#' @export
is.hdClass <- function(x) {
  inherits(x, "hdClass")
}

#' Check if an object is of class 'imgClass'
#'
#' @param x An object to test.
#' @return Logical; TRUE if the object inherits from class 'imgClass', FALSE otherwise.
#'
#' @examples
#' is.imgClass(imgClass(list(matrix(rnorm(16), 4), matrix(rnorm(16), 4))))
#' is.imgClass(matrix(1:4, 2))
#' @export
is.imgClass <- function(x) {
  inherits(x, "imgClass")
}

