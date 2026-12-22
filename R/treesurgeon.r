###################### treesurgeon v.0.2 ######################
################### J. N. Keating, 06/04/24 ###################

################### Data ###################

#' Early vertebrate skeleton data
#'
#' Phylogeny and associated morphological character data modified from Keating & Donoghue (2016), O'shea et al (2019), de Buffrénil et al (2016) and Witzmann (2009).
#'
#' @docType data
#'
#' @usage data(vert_data)
#'
#' @format time tree of class 'phylo' representing the relationships of the 71 vertebrate taxa. Associated morphological character data ('morph') is included as an object of class 'data.frame'.
#'
#' @keywords datasets
#'
#' @references Keating, J.N. and Donoghue, P.C., 2016. Histology and affinity of anaspids, and the early evolution of the vertebrate dermal skeleton. Proceedings of the Royal Society B: Biological Sciences, 283(1826), p.20152917. \cr
#' O'Shea, J., Keating, J.N. and Donoghue, P.C., 2019. The dermal skeleton of the jawless vertebrate Tremataspis mammillata (Osteostraci, stem‐Gnathostomata). Journal of morphology, 280(7), pp.999-1025. \cr
#' de Buffrénil, V., Clarac, F., Canoville, A. and Laurin, M., 2016. Comparative data on the differentiation and growth of bone ornamentation in gnathostomes (Chordata: Vertebrata). Journal of Morphology, 277(5), pp.634-670. \cr
#' Witzmann, F, 2009. Comparative histology of sculptured dermal bones in basal tetrapods, and the implications for the soft tissue dermis. Palaeodiversity, 2(233), p.e270.
#'
#' @examples
#' data(vert_data)
#' plot(vert_data, cex = 0.5, no.margin = T)
#' head(vert_data$morph)
"vert_data"


#' Character matrix of Keating & Donoghue 2016
#'
#' Morphological taxon-by-character matrix of Keating & Donoghue 2016.
#'
#' @docType data
#'
#' @usage data(KeatingDonoghue)
#'
#' @format an object of class matrix (array).
#'
#' @keywords datasets
#'
#' @references Keating, J.N. and Donoghue, P.C., 2016. Histology and affinity of anaspids, and the early evolution of the vertebrate dermal skeleton. Proceedings of the Royal Society B: Biological Sciences, 283(1826), p.20152917.
#'
#' @examples
#' data(KeatingDonoghue)
#' head(KeatingDonoghue)
"KeatingDonoghue"


#' Tree from Keating & Donoghue 2016
#'
#' Phylogenetic tree inferred from the morphological matrix of Keating & Donoghue 2016.
#'
#' @docType data
#'
#' @usage data(KeatingDonoghueTree)
#'
#' @format an object of class "phylo".
#'
#' @keywords datasets
#'
#' @references Keating, J.N. and Donoghue, P.C., 2016. Histology and affinity of anaspids, and the early evolution of the vertebrate dermal skeleton. Proceedings of the Royal Society B: Biological Sciences, 283(1826), p.20152917.
#'
#' @examples
#' data(KeatingDonoghueTree)
#' plot(KeatingDonoghueTree)
"KeatingDonoghueTree"


#' Dinosaur-bird integument data
#'
#' Phylogeny and associated integument character data modified from Cockx et al (2024, in prep).
#'
#' @docType data
#'
#' @usage data(dino_data)
#'
#' @format time tree of class 'phylo' representing the relationships of the 96 archosaur taxa (predominantly theropods). Integument character data ('morph') is included as an object of class 'data.frame'. Character state decriptions ('state_labels') for each of the three integument characters are included as a list.
#'
#' @keywords datasets
#'
#' @references Cockx et al (2024, in prep)
#'
#' @examples
#' data(dino_data)
#' plot(dino_data, cex = 0.5, no.margin = T)
#' head(dino_data$morph)
"dino_data"


#' Total-evidence dataset from Lavoue (2016).
#'
#' A list comprising morphological and molecular data partitions which make up the total-evidence phylogenetic dataset of Osteoglossiformes from Lavoue (2016).
#'
#' @docType data
#'
#' @usage data(Lavoue2016)
#'
#' @format A 'list' object
#'
#' @keywords datasets
#'
#' @references Lavoué, S., 2016. Was Gondwanan breakup the cause of the intercontinental distribution of Osteoglossiformes? A time-calibrated phylogenetic test combining molecular, morphological, and paleontological evidence. Molecular Phylogenetics and Evolution, 99, pp.34-43.
#' @examples
#' data(Lavoue2016)
#' combined_data <- cat_data(Lavoue2016$standard, Lavoue2016$dna, use.part.info = F)
#' ## Visualise
#' if (!require("BiocManager", quietly = TRUE)) {
#'     install.packages("BiocManager")
#' }
#' BiocManager::install("ComplexHeatmap")
#' library(ComplexHeatmap)
#' df <- t(as.data.frame(combined_data))
#' df <- tolower(df)
#' df[df == "?"] <- NA
#' df[df == "-"] <- NA
#' df[df == "n"] <- NA
#' states <- as.character(na.omit(unique(as.character(df))))
#' cols <- rep("x", length(states))
#' names(cols) <- states
#' morph_states <- suppressWarnings(which(is.na(as.numeric(names(cols))) == F))
#' mol_states <- which(names(cols) %in% c("a", "c", "g", "t"))
#' cols[morph_states] <- hcl.colors(n = length(morph_states), palette = "Hawaii")
#' cols[mol_states] <- hcl.colors(n = length(mol_states), palette = "zissou")
#' cols[-c(mol_states, morph_states)] <- hcl.colors(n = length(cols[-c(mol_states, morph_states)]), palette = "Cividis")
#' Heatmap(df[, 1:1500], row_names_side = "left", col = cols, na_col = "white", name = "states")
#'
"Lavoue2016"
################### Functions ###################

#' Read nexus data file.
#'
#' This function is a modification of the ape function read.nexus.data(). The function has been modified so that it can read MrBayes files with partitions comprising different data types (e.g. datatype=mixed).
#' @param file a file name specified by either a variable of mode character, or a double-quoted string.
#' @param use.part.info logical. If true, matrices of different data types will be stored separately. If true, all data types will be concatenated.
#' @return a list object of class nexdat or multi_nexdat.
#' @details The read.nexus.data() function from ape has been modified so that it can read MrBayes mixed data files, either as a single matrix with data types concatenated or as a list of matrices organised by datatype. In addition to this change, the function has been modified so that it can handle spaces in polymorphic or uncertain characters (e.g. (0 1), {0 1}). Due to this change, the function no longer checks if there are spaces in taxon names. Please ensure that spaces in taxon names are removed prior to using this function as they will cause the data to be read incorrectly.
#' @examples
#' ## Use read.nexdat to read a data file in NEXUS format into object x
#' ## Not run: x <- read_nexdat("file.nex")
#' @export

read_nexdat <- function(file, use.part.info = F) {
    "replace.single.quotes" <- function(x, start = 1L) {
        z <- unlist(gregexpr("'", x))
        if (length(z) %% 2) {
            # warning("wrong number of single quotes around labels")
            warning(paste0("odd number of single quotes (", length(z), "): label(s) unchanged"))
            return(x)
        }
        i <- 1
        while (i < length(z)) {
            tmp <- substr(x, z[i], z[i + 1])
            substr(x, z[i], z[i + 1]) <- gsub("\\s+", "_", tmp)
            i <- i + 2
        }
        gsub("'", "", x)
    }

    "find.ntax" <- function(x) {
        for (i in 1:NROW(x)) {
            if (any(f <- grep("\\bntax", x[i], ignore.case = TRUE))) {
                ntax <- as.numeric(sub("(.+?)(ntax\\s*\\=\\s*)(\\d+)(.+)",
                    "\\3", x[i],
                    perl = TRUE, ignore.case = TRUE
                ))
                break
            }
        }
        ntax
    }
    "find.nchar" <- function(x) {
        for (i in 1:NROW(x)) {
            if (any(f <- grep("\\bnchar", x[i], ignore.case = TRUE))) {
                nchar <- as.numeric(sub("(.+?)(nchar\\s*\\=\\s*)(\\d+)(.+)",
                    "\\3", x[i],
                    perl = TRUE, ignore.case = TRUE
                ))
                break
            }
        }
        nchar
    }
    "find.matrix.line" <- function(x) {
        begin.characters <- grep(
            "^\\s*begin\\s+characters",
            x,
            ignore.case = TRUE
        )

        if (length(begin.characters) > 0) {
            for (i in begin.characters[1]:length(x)) {
                if (grepl(
                    "^\\s*matrix\\s*$",
                    x[i],
                    ignore.case = TRUE
                )) {
                    return(i)
                }
            }
        }

        # fallback for standard DATA block
        for (i in seq_along(x)) {
            if (grepl(
                "^\\s*matrix\\s*$",
                x[i],
                ignore.case = TRUE
            )) {
                return(i)
            }
        }

        stop("Could not locate MATRIX block")
    }

    "find.datatype.line" <- function(x) {
        for (i in 1:NROW(x)) {
            if (any(f <- grep("datatype", x[i], ignore.case = TRUE))) {
                matrix.line <- as.numeric(i)
                break
            }
        }
        matrix.line
    }

    "get.partition.info" <- function(x) {
        part.info <- data.frame()
        x <- strsplit(gsub("[\\(\\)]", "", regmatches(x, gregexpr("\\(.*?\\)", x))[[1]]), ",")[[1]]
        for (i in 1:length(x)) {
            str_info <- stringr::str_extract_all(x[[i]], "\\b\\w+\\b")[[1]]
            newrow <- data.frame("partition" = tolower(str_info[[1]]), "start" = as.numeric(str_info[[2]]), "end" = as.numeric(str_info[[3]]))
            part.info <- rbind(part.info, newrow)
        }
        return(part.info)
    }

    "trim.whitespace" <- function(x) {
        gsub("\\s+", "", x)
    }
    "trim.semicolon" <- function(x) {
        gsub(";", "", x)
    }
    "is.poly.start" <- function(x) {
        return("(" == x || "{" == x)
    }
    "is.poly.end" <- function(x) {
        return(")" == x || "}" == x)
    }
    "get.polymorphism" <- function(x) {
        position <- 1

        while (position <= length(x)) {
            if (x[position] %in% c("(", "{")) {
                open_bracket <- x[position]

                close_bracket <- ifelse(
                    open_bracket == "(",
                    ")",
                    "}"
                )

                poly_end <- position + 1

                while (x[poly_end] != close_bracket) {
                    poly_end <- poly_end + 1

                    if (poly_end > length(x)) {
                        stop(
                            "missing closing bracket for character at position ",
                            position
                        )
                    }
                }

                state <- paste(
                    x[(position + 1):(poly_end - 1)],
                    collapse = " "
                )

                x[position] <- paste0(
                    open_bracket,
                    state,
                    close_bracket
                )

                x <- x[-c((position + 1):poly_end)]
            }

            position <- position + 1
        }

        x
    }

    "convert.slash.uncertainty" <- function(x) {
        m <- gregexpr(
            "[A-Za-z0-9]+(?:/[A-Za-z0-9]+)+",
            x,
            perl = TRUE
        )[[1]]

        if (m[[1]] == -1) {
            return(x)
        }

        matches <- regmatches(x, list(m))[[1]]

        replacements <- vapply(
            matches,
            function(z) {
                paste0(
                    "{",
                    paste(
                        strsplit(z, "/", fixed = TRUE)[[1]],
                        collapse = " "
                    ),
                    "}"
                )
            },
            character(1)
        )

        regmatches(x, list(m)) <- list(replacements)

        x
    }

    X <- scan(
        file = file, what = character(), sep = "\n", quiet = TRUE,
        comment.char = "[", strip.white = TRUE
    )
    ntax <- find.ntax(X)
    nchar <- find.nchar(X)
    matrix.line <- find.matrix.line(X)
    start.reading <- matrix.line + 1
    Obj <- list()
    length(Obj) <- ntax
    i <- 1
    pos <- 0
    tot.nchar <- 0
    tot.ntax <- 0
    single.quotes <- grepl("'", X)
    if (any(single.quotes)) {
        to.replace <- which(single.quotes)
        for (j in to.replace) {
            X[[j]] <- replace.single.quotes(X[[j]])
        }
    }
    for (j in start.reading:NROW(X)) {
        Xj <- trim.semicolon(X[j])
        if (Xj == "") {
            break
        }
        if (any(jtmp <- grep("\\bend\\b", X[j],
            perl = TRUE,
            ignore.case = TRUE
        ))) {
            break
        }
        Xj <- gsub("\t", " ", Xj)
        Xj <- paste(sub(" .*", "", Xj), "  ", gsub(" ", "", sub("^\\S+\\s+", "", Xj), fixed = TRUE))
        ts <- unlist(strsplit(Xj, "(?<=\\S)(\\s+)(?=\\S)", perl = TRUE))
        if (length(ts) > 2) {
            stop("nexus parser does not handle spaces in sequences or taxon names (ts>2)")
        }
        if (length(ts) != 2) {
            stop("nexus parser failed to read the sequences (ts!=2)")
        }
        Seq <- trim.whitespace(ts[2])
        Name <- trim.whitespace(ts[1])
        nAME <- paste(c("\\b", Name, "\\b"), collapse = "")
        if (any(l <- grep(nAME, names(Obj)))) {
            Seq <- convert.slash.uncertainty(Seq)

            tsp <- strsplit(Seq, NULL)[[1]]

            if (any(tsp %in% c("(", "{"))) {
                tsp <- get.polymorphism(tsp)
            }

            for (k in 1:length(tsp)) {
                p <- k + pos
                Obj[[l]][p] <- tsp[k]
                chars.done <- k
            }
        } else {
            names(Obj)[i] <- Name

            Seq <- convert.slash.uncertainty(Seq)

            tsp <- strsplit(Seq, NULL)[[1]]

            if (any(tsp %in% c("(", "{"))) {
                tsp <- get.polymorphism(tsp)
            }

            for (k in 1:length(tsp)) {
                p <- k + pos
                Obj[[i]][p] <- tsp[k]
                chars.done <- k
            }
        }
        tot.ntax <- tot.ntax + 1
        if (tot.ntax == ntax) {
            i <- 1
            tot.ntax <- 0
            tot.nchar <- tot.nchar + chars.done
            if (tot.nchar == nchar * ntax) {
                print("ntot was more than nchar*ntax")
                break
            }
            pos <- tot.nchar
        } else {
            i <- i + 1
        }
    }
    if (tot.ntax != 0) {
        cat("ntax:", ntax, "differ from actual number of taxa in file?\n")
        stop("nexus parser did not read names correctly (tot.ntax!=0)")
    }
    for (i in 1:length(Obj)) {
        if (length(Obj[[i]]) != nchar) {
            cat(names(Obj[i]), "has", length(Obj[[i]]), "characters\n")
            stop("nchar differ from sequence length (length(Obj[[i]])!=nchar)")
        }
    }
    Obj <- lapply(Obj, tolower)
    if (use.part.info == T) {
        part_line <- find.datatype.line(X)
        p.info <- get.partition.info(X[[part_line]])
        Obj.info <- list()
        for (i in 1:nrow(p.info)) {
            Obj.info[[i]] <- lapply(Obj, function(x) x[p.info[i, 2]:p.info[i, 3]])
            class(Obj.info[[i]]) <- c("nexdat", "list")
        }
        names(Obj.info) <- p.info[, 1]
        Obj <- Obj.info
        class(Obj) <- c("multi_nexdat", "list")
    } else {
        class(Obj) <- c("nexdat", "list")
    }
    Obj
}


#' Convert phyDat_to_nexdat.
#'
#' This function coverts phylogenetic data in phyDat format to list format, equivalent to the output of read.nexus.data() or read.nexdat().
#' @param x an object of class 'phyDat'.
#' @return an object of class 'nexdat'.
#' @details Note that phyDat objects can be converted to matrix objects using the as.character() function.
#' @examples
#' install.packages("phangorn")
#' library(phangorn)
#' data("Laurasiatherian")
#' x <- phyDat_to_nexdat(Laurasiatherian)
#' @export

phyDat_to_nexdat <- function(x) {
    if (any(class(x) != "phyDat")) {
        stop("data is not phyDat object!")
    }
    x.mat <- as.character(x)
    x.list <- lapply(1:nrow(x.mat), function(i) x.mat[i, ])
    names(x.list) <- rownames(x.mat)
    class(x.list) <- c("nexdat", "list")
    return(x.list)
}


#' Get ultrametric edge lengths
#'
#' Function to generate ultrametric edge lengths for tree plots.
#' @importFrom ape rtree Nedge plot.phylo node.depth.edgelength
#' @importFrom phangorn Descendants
#' @param tree a tree object of class 'phylo'.
#' @return a tree object of class 'phylo' with ultrametric edge lengths.
#' @details This function is equivalent to plot.tree(node.depth = 2) except that a vector of edge.lengths are included in the output 'phylo' object.
#' @examples
#' t1 <- rtree(30)
#' plot(t1)
#' t2 <- u_edge_lengths(t1)
#' plot(t2)
#' @export

u_edge_lengths <- function(tree) {
    if (class(tree) != "phylo") {
        stop("tree is not 'phylo' object")
    }
    tree$edge.length <- rep(1, Nedge(tree))
    nheights <- node.depth.edgelength(tree)
    theight <- max(nheights)
    for (i in 1:Ntip(tree)) {
        edge_id <- which(tree$edge[, 2] == i)
        tree$edge.length[edge_id] <- tree$edge.length[edge_id] + (theight - nheights[i])
    }
    for (i in 1:Nnode(tree)) {
        kids <- unlist(Descendants(tree, i + Ntip(tree), type = "tips"))
        clade_tip_L <- unlist(lapply(kids, function(x) tree$edge.length[[which(tree$edge[, 2] == x)]]))
        mintipL <- min(clade_tip_L)
        if (mintipL > 1) {
            Ldiff <- mintipL - 1
            for (j in kids) {
                edge_j <- which(tree$edge[, 2] == j)
                tree$edge.length[edge_j] <- tree$edge.length[edge_j] - Ldiff
            }
            edge_i <- which(tree$edge[, 2] == i + Ntip(tree))
            tree$edge.length[edge_i] <- tree$edge.length[edge_i] + Ldiff
        }
    }
    return(tree)
}


#' Calculate support values for a specific tree given a sample of trees
#'
#' Function to calculate support values for a specific tree (e.g. a consensus tree, maximum clade credibility tree, maximum likelihood tree etc.) given a sample of trees (e.g. posterior trees, bootstrap replicate trees, most parsimonious trees).
#' @param trees a tree object of class 'multiPhylo'.
#' @param con a tree object of class 'phylo'.
#' @param digits integer indicating the number of decimal places to round to.
#' @return A tree object of class 'phylo' with node labels equivalent to clade support.
#' @details This function is a wrapper for the ape function prop.clades.
#' @examples
#' best_tree <- rtree(20)
#' sample_trees <- list()
#' for (i in 1:100) {
#'     sample_trees[[i]] <- rSPR(best_tree, 1)
#' }
#' class(sample_trees) <- "multiPhylo"
#' best_tree <- clade_support(sample_trees, best_tree)
#' plot(best_tree)
#' nodelabels(text = best_tree$node.label)
#' @export

clade_support <- function(trees, con, digits = 2) {
    if (is.rooted(con) == F) {
        stop("Consensus tree is not rooted!")
    }
    con$node.label <- round(prop.clades(con, trees) / length(trees), digits)
    con$node.label[is.na(con$node.label)] <- 0
    return(con)
}

#' Root a tree below a user-specified node.
#'
#' Function to root a tree at the midpoint of the branch ancestral to the user-specified node.
#' @usage root_node(tree, node)
#' @param tree a tree object of class 'phylo'.
#' @param node number of the node or tip descending from the target branch in tree$edge. Alternatively, the user can specify a numeric vector of node/tip numbers, in which case the function will attempt to root the tree on the edge descending from the most recent common ancestor of the specified nodes/tips.
#' @return A tree object of class 'phylo'.
#' @details This function is a wrapper for the phytools function reroot(), which is more flexible as you can specify a position on an edge at which to root the tree. However, 99 times out of 100, I want to root at the midpoint of an edge. This function does this automatically. It also allows for rooting a tree with no edge.lengths, which returns an error when attempted with reroot(). See also the castor function root_in_edge(), which is similar to reroot().
#' @examples
#' ## Example with edge lengths
#' t <- rtree(10)
#' plot(t, label.offset = 0.1)
#' tiplabels()
#' t2 <- root_node(t, 2)
#' plot(t2, label.offset = 0.1)
#' tiplabels()
#' ## Example without edge lengths
#' t3 <- t
#' t3$edge.length <- NULL
#' plot(t3, label.offset = 0.1)
#' tiplabels()
#' t4 <- root_node(t3, 2)
#' plot(t4, label.offset = 0.1)
#' tiplabels()
#' @export

root_node <- function(tree, node) {
    if (length(node) > 1) {
        if (is.rooted(tree) == F) {
            stop("tree is unrooted!")
        }
        node <- mrca.phylo(tree, node = c(node))
    }
    edge.lengths <- TRUE
    if (length(tree$edge.length) == 0) {
        edge.lengths <- FALSE
        tree$edge.length <- rep(1, nrow(tree$edge))
    }
    n.edge <- which(tree$edge[, 2] == node)
    tree <- reroot(tree, node, position = tree$edge.length[[n.edge]] / 2)
    if (edge.lengths == FALSE) {
        tree$edge.length <- NULL
    }
    return(tree)
}


#' Get rate index matrix.
#'
#' Function to generate an index matrix for discrete character evolution models.
#' Independent transition rates are labelled 1, 2, 3, etc., while diagonal entries are 0.
#' @param model character. The model of discrete character evolution. One of "ER", "SYM", "ASYM", or "ARD".
#' @param ordered logical. If TRUE, only adjacent state transitions are allowed (i.e. ordered character). Default is FALSE.
#' @param states numeric or character vector. Either the number of states or a vector of state labels.
#' @return A square numeric matrix of size n x n, where n is the number of states. Off-diagonal entries indicate rate classes, and diagonal entries are 0.
#' @details This function constructs an index matrix suitable for use in likelihood-based discrete character models (e.g. Mk models).
#' The structure of the matrix depends on the specified model:
#' \itemize{
#'   \item ER: All allowed transitions share a single rate.
#'   \item SYM: Forward and reverse transitions share the same rate (q_ij = q_ji).
#'   \item ASYM: All forward transitions (i < j) share one rate, and all backward transitions (i > j) share another rate.
#'   \item ARD: All transitions are assigned independent rates.
#' }
#' If ordered = TRUE, only transitions between adjacent states are permitted (i.e. |i - j| = 1).
#' State labels (if provided) are used as row and column names of the matrix.
#' @examples
#' # 3-state ER model
#' get_index_matrix(model = "ER", states = 3)
#'
#' # 4-state SYM model with labels
#' get_index_matrix(model = "SYM", states = c("A", "B", "C", "D"))
#'
#' # Ordered ASYM model
#' get_index_matrix(model = "ASYM", ordered = TRUE, states = 4)
#'
#' # Fully parameterised ARD model
#' get_index_matrix(model = "ARD", states = 3)
#' @export

get_index_matrix <- function(model = c("ER", "SYM", "ASYM", "ARD"),
                             ordered = FALSE,
                             states = NULL) {
    model <- match.arg(model)

    if (is.null(states)) {
        stop("Please provide 'states' (either number of states or state labels).")
    }

    if (length(states) == 1 && is.numeric(states)) {
        n <- states
        state_labels <- as.character(seq_len(n))
    } else {
        state_labels <- as.character(states)
        n <- length(states)
    }

    Q <- matrix(0, n, n)
    rownames(Q) <- colnames(Q) <- state_labels

    rate_id <- 1

    if (model == "ER") {
        for (i in 1:n) {
            for (j in 1:n) {
                if (i != j && (!ordered || abs(i - j) == 1)) {
                    Q[i, j] <- 1
                }
            }
        }
    } else if (model == "SYM") {
        for (i in 1:(n - 1)) {
            for (j in (i + 1):n) {
                if (!ordered || abs(i - j) == 1) {
                    Q[i, j] <- rate_id
                    Q[j, i] <- rate_id
                    rate_id <- rate_id + 1
                }
            }
        }
    } else if (model == "ASYM") {
        forward_id <- 1
        backward_id <- 2

        for (i in 1:n) {
            for (j in 1:n) {
                if (i != j && (!ordered || abs(i - j) == 1)) {
                    if (i < j) {
                        Q[i, j] <- forward_id
                    } else {
                        Q[i, j] <- backward_id
                    }
                }
            }
        }
    } else if (model == "ARD") {
        for (i in 1:n) {
            for (j in 1:n) {
                if (i != j && (!ordered || abs(i - j) == 1)) {
                    Q[i, j] <- rate_id
                    rate_id <- rate_id + 1
                }
            }
        }
    }

    return(Q)
}


#' Root multiple trees below a user-specified node.
#'
#' Function to root all trees in a multiPhylo object at the midpoint of a branch ancestral to a user-specified node.
#' @usage root_node(trees, node)
#' @param trees a tree object of class 'multiPhylo'.
#' @param node number of the node or tip descending from the target branch in tree$edge. Alternatively, the user can specify a numeric vector of node/tip numbers, in which case the function will attempt to root the tree on the edge descending from the most recent common ancestor of the specified nodes/tips.
#' @return a tree object of class 'phylo'.
#' @details see help for root_node(). This function assumes that tip labels are identical in each tree of the multiPhylo object. Internal node labels will differ between trees of different topologies, thus it is recommended that multiPhylo objects are rooted by specifying a tip or multiple tips.
#' @examples
#' trees <- rmtree(100, 10)
#' trees2 <- root_multi(trees, 2)
#' @export

root_multi <- function(trees, node) {
    ref <- trees[[1]]$tip.label

    same_order <- all(vapply(
        trees[-1],
        function(tr) identical(tr$tip.label, ref),
        logical(1)
    ))

    if (!same_order) {
        warning(
            "Trees have different tip-label orders. You may be rooting trees inconsistently. Consider using ape:::.compressTipLabel() before proceeding."
        )
    }

    if (length(node) > 1) {
        if (any(!is.rooted(trees))) {
            stop("some trees are unrooted!")
        }
    }

    trees <- lapply(
        trees,
        FUN = root_node,
        node = node
    )

    class(trees) <- "multiPhylo"

    trees
}


#' Collapse nodes below a threshold value using node labels.
#'
#' Function to collapse all nodes of a phylo object with numeric node labels that are less than user-specified threshold value.
#' @param tree a tree object of class 'phylo'.
#' @param threshold a numeric value. All nodes with a numeric node.label less than the threshold will be collapsed.
#' @return a tree object of class 'phylo'.
#' @details This function requires the phylo object to have numeric node labels specified (e.g. tree$node.label).
#' @examples
#' ## simulate two groups of trees
#' set.seed(8)
#' t1 <- rtree(10)
#' trees1 <- t1
#' for (i in 1:49) {
#'     trees1 <- c(trees1, rSPR(t1, 1))
#' }
#' t2 <- rSPR(t1, 3)
#' t2 <- multi2di(t2)
#' trees2 <- t2
#' for (i in 1:49) {
#'     trees2 <- c(trees2, rSPR(t2, 1))
#' }
#' trees <- c(trees1, trees2)
#' ## get maximum clade credibility tree
#' mcc <- maxCladeCred(trees)
#' plot(mcc)
#' ## calculate clade_support values
#' mcc <- clade_support(trees, mcc, digits = 2)
#' nodelabels(text = mcc$node.label)
#' ## collapse nodes with less than 50% support
#' mcc_collapsed <- collapse_thresh(mcc, 0.5)
#' plot(mcc_collapsed)
#' nodelabels(text = mcc_collapsed$node.label)
#' @export

collapse_thresh <- function(tree, threshold) {
    if (is.numeric(tree$node.label) == F) {
        stop("tree requires numeric node labels!")
    }
    if (length(tree$node.label) != Nnode(tree)) {
        stop("node.label length does not equal the number of tree nodes!")
    }
    nl <- tree$node.label[which(tree$node.label >= threshold)]
    tree <- TreeTools::CollapseNode(tree, nodes = which(tree$node.label < threshold) + Ntip(tree))
    tree$node.label <- nl
    return(tree)
}


#' Make perfectly symmetrical tree.
#'
#' Function to generate a perfectly symmetrical (balanced) tree with equal edge lengths and a height of 1.
#' @param n number of tips to generate. Must be in the geometric sequence: a1=2, r=2 (e.g. 2, 4, 8, 16, 32...).
#' @return a tree object of class 'phylo'.
#' @examples
#' t <- make_sym_tree(64)
#' plot(t, show.tip.label = F)
#' @export

make_sym_tree <- function(n = 32) {
    if (((log2(n)) %% 1 == 0) == FALSE) {
        stop("n is not in the geometric sequence: a1= 2, r = 2")
    }
    taxa <- paste("t", 1:n, sep = "")
    taxa <- as.list(taxa)
    repeat{
        taxa2 <- list()
        j <- 0
        for (i in 1:(length(taxa) / 2)) {
            taxa2[[i]] <- paste("(", taxa[[(i + j)]], ",", taxa[[(i + j + 1)]], ")", sep = "")
            j <- j + 1
        }
        taxa <- taxa2
        if (length(taxa) == 1) {
            break
        }
    }
    tree <- paste(taxa[[1]], ";", sep = "")
    tree <- read.newick(text = tree)
    tree$edge.length <- rep(1 / (log2(n)), nrow(tree$edge))
    return(tree)
}


#' Make perfectly asymmetrical tree.
#'
#' Function to generate a perfectly asymmetrical (unbalanced) tree with equal edge lengths and a height of 1.
#' @param n number of tips to generate.
#' @return a tree object of class 'phylo'.
#' @examples
#' t <- make_asym_tree(64)
#' plot(t, show.tip.label = F)
#' @export

make_asym_tree <- function(n = 32) {
    taxa <- paste("t", 1:n, sep = "")
    taxa <- as.list(taxa)
    bl <- 1 / (n - 1)
    tree <- paste(taxa[[1]], ":", bl, sep = "")
    for (i in 2:n) {
        tree <- paste("(", tree, ",", taxa[[i]], ":", (bl * (i - 1)), ")", sep = "")
        if (i != n) {
            tree <- paste(tree, ":", bl, sep = "")
        }
    }
    tree <- paste(tree, ";", sep = "")
    tree <- read.newick(text = tree)
    return(tree)
}

#' Get rate index matrix.
#'
#' Function to generate an index matrix for discrete character evolution models.
#' Independent transition rates are labelled 1, 2, 3, etc., while diagonal entries are 0.
#' @param model character. The model of discrete character evolution. One of "ER", "SYM", "ASYM", or "ARD".
#' @param ordered logical. If TRUE, only adjacent state transitions are allowed (i.e. ordered character). Default is FALSE.
#' @param states numeric or character vector. Either the number of states or a vector of state labels.
#' @return A square numeric matrix of size n x n, where n is the number of states. Off-diagonal entries indicate rate classes, and diagonal entries are 0.
#' @details This function constructs an index matrix suitable for use in likelihood-based discrete character models (e.g. Mk models).
#' The structure of the matrix depends on the specified model:
#' \itemize{
#'   \item ER: All allowed transitions share a single rate.
#'   \item SYM: Forward and reverse transitions share the same rate (q_ij = q_ji).
#'   \item ASYM: All forward transitions (i < j) share one rate, and all backward transitions (i > j) share another rate.
#'   \item ARD: All transitions are assigned independent rates.
#' }
#' If ordered = TRUE, only transitions between adjacent states are permitted (i.e. |i - j| = 1).
#' State labels (if provided) are used as row and column names of the matrix.
#' @examples
#' # 3-state ER model
#' get_index_matrix(model = "ER", states = 3)
#'
#' # 4-state SYM model with labels
#' get_index_matrix(model = "SYM", states = c("A", "B", "C", "D"))
#'
#' # Ordered ASYM model
#' get_index_matrix(model = "ASYM", ordered = TRUE, states = 4)
#'
#' # Fully parameterised ARD model
#' get_index_matrix(model = "ARD", states = 3)
#' @export

get_index_matrix <- function(model = c("ER", "SYM", "ASYM", "ARD"),
                             ordered = FALSE,
                             states = NULL) {
    model <- match.arg(model)

    if (is.null(states)) {
        stop("Please provide 'states' (either number of states or state labels).")
    }

    if (length(states) == 1 && is.numeric(states)) {
        n <- states
        state_labels <- as.character(seq_len(n))
    } else {
        state_labels <- as.character(states)
        n <- length(states)
    }

    Q <- matrix(0, n, n)
    rownames(Q) <- colnames(Q) <- state_labels

    rate_id <- 1

    if (model == "ER") {
        for (i in 1:n) {
            for (j in 1:n) {
                if (i != j && (!ordered || abs(i - j) == 1)) {
                    Q[i, j] <- 1
                }
            }
        }
    } else if (model == "SYM") {
        for (i in 1:(n - 1)) {
            for (j in (i + 1):n) {
                if (!ordered || abs(i - j) == 1) {
                    Q[i, j] <- rate_id
                    Q[j, i] <- rate_id
                    rate_id <- rate_id + 1
                }
            }
        }
    } else if (model == "ASYM") {
        forward_id <- 1
        backward_id <- 2

        for (i in 1:n) {
            for (j in 1:n) {
                if (i != j && (!ordered || abs(i - j) == 1)) {
                    if (i < j) {
                        Q[i, j] <- forward_id
                    } else {
                        Q[i, j] <- backward_id
                    }
                }
            }
        }
    } else if (model == "ARD") {
        for (i in 1:n) {
            for (j in 1:n) {
                if (i != j && (!ordered || abs(i - j) == 1)) {
                    Q[i, j] <- rate_id
                    rate_id <- rate_id + 1
                }
            }
        }
    }

    return(Q)
}


#' Get tip priors.
#'
#' Function to extract tip priors for ancestral state estimation from a character vector, list or data.frame.
#' @param morph a character vector, list or data.frame coded in 'standard' format (e.g. morphological data).
#' @param treat.as.observed logical. If true, uncertainty (e.g. missing data, state ambiguities) are treated as observed and assigned a probability of 1. If false, uncertainty is treated as not observed directly. Probability is split equally between ambiguous states.
#' @param extar_state logical. If TRUE, inapplicable codings ('-') will be treated as an additional state.
#' @return A 'list' of numeric matrices of length n, where n is equal to the number of characters included in the input. Each matrix is size i * j, where i is the number of taxa and j is the number of states included in the nth character. Each cell represents the likelihood of observing state j in taxon i.
#' @details This function converts categorical characters, coded in 'standard' format (e.g. '0', '1', '2', '-', '?', '0/1') into a 2D tip prior matrix, or list of 2D tip prior matrices. These matrices can be used instead of character vectors in some ancestral state estimation functions (e.g. castor: asr_mk_model(), phytools: fitMk()). The function assigns equal prior probability to observing any state if data are coded as missing ('?') or inapplicable ('-'). If data are coded as polymorphic or uncertain between specified states (e.g. '0/1'. '(0 1)'), prior probability is divided equally between possible states. If extra_state is set to TRUE, inapplicable characters are considered an additional state. This may be useful when dealing with datasets that employ an atomised coding strategy in which absence / presence of a trait is coded seperately from the condition of the trait (e.g. red, blue). In these cases, the coding of 'inapplicable' in the condition character is logically equivalent to absent.
#' @examples
#' ## Load data
#' data(vert_data)
#' head(vert_data$morph)
#' ## Convert secondary osteon character to tip priors, interpreting inapplicable ('-') as an additional state (i.e. absent).
#' tp <- get_tip_priors(vert_data$morph[, 2], extra_state = T)
#' colnames(tp[[1]]) <- c("bone absent", "secondary osteons absent", "secondary osteons present")
#' ## conduct ancestral state analysis using phytools.
#' fitER <- fitMk(tree = vert_data, x = tp[[1]], model = "ER")
#' plot(ancr(fitER), legend = "topleft")
#' @export

get_tip_priors <- function(morph, treat.as.observed = TRUE, extra_state = F) {
    if (is.atomic(morph) == T) {
        morph_df <- as.data.frame(morph)
    } else if (any(class(morph) == "list")) {
        morph_df <- t(as.data.frame(morph))
    } else if (class(morph) == "list") {
        morph_df <- t(as.data.frame(morph))
    } else {
        morph_df <- morph
    }
    results <- list()
    for (n in 1:ncol(morph_df)) {
        states <- list()
        inap <- numeric()
        uncertain <- numeric()
        for (i in 1:nrow(morph_df)) {
            state_i <- morph_df[i, n]
            if (is.na(suppressWarnings(as.numeric(state_i)))) {
                if (extra_state == T) {
                    if (state_i == "-") {
                        inap <- c(inap, i)
                    }
                    if (state_i == "?") {
                        uncertain <- c(uncertain, i)
                    }
                }
                if (extra_state == F) {
                    if (state_i == "?" || state_i == "-") {
                        uncertain <- c(uncertain, i)
                    }
                }
                if (grepl("/", state_i, fixed = TRUE)) {
                    states[[i]] <- as.numeric(unlist(strsplit(state_i, "/"))) + 1
                } else if (grepl("(", state_i, fixed = TRUE)) {
                    state_i <- gsub(
                        "\\(", "",
                        gsub(
                            "\\)", "",
                            gsub(
                                " ", "",
                                state_i
                            )
                        )
                    )
                    states[[i]] <- as.numeric(unlist(strsplit(state_i, ""))) + 1
                } else if (grepl("{", state_i, fixed = TRUE)) {
                    state_i <- gsub(
                        "\\{", "",
                        gsub(
                            "\\}", "",
                            gsub(
                                " ", "",
                                state_i
                            )
                        )
                    )
                    states[[i]] <- as.numeric(unlist(strsplit(state_i, ""))) + 1
                }
            } else {
                states[[i]] <- as.numeric(state_i) + 1
            }
        }
        n_states <- max(na.omit(unlist(states)))
        if (extra_state == T) {
            if (length(inap) > 0) {
                n_states <- n_states + 1
                states <- lapply(states, function(x) {
                    x + 1
                })
                for (j in inap) {
                    states[j] <- 1
                }
            }
        }
        if (n_states == -Inf) {
            tip_priors <- NA
        } else {
            for (j in uncertain) {
                states[[j]] <- 1:n_states
            }
            tip_priors <- matrix(0, nrow(morph_df), n_states)
            for (k in 1:nrow(morph_df)) {
                for (l in states[[k]]) {
                    if (treat.as.observed == T) {
                        tip_priors[k, l] <- 1
                    } else {
                        tip_priors[k, l] <- 1 / length(states[[k]])
                    }
                }
            }
            rownames(tip_priors) <- row.names(morph_df)
            colnames(tip_priors) <- 1:ncol(tip_priors)
            results[[n]] <- tip_priors
        }
    }
    return(results)
}

#' Amalgamate tip priors.
#'
#' Function to amalgamate tip priors for ancestral state estimation.
#' @param tp_1 an object of class 'data.frame' compising the tip priors of the controlling character.
#' @param tp_2 an object of class 'data.frame' compising the tip priors of the dependent character.
#' @param type either "SMM" or "ED"
#' #' @return An object of class 'data.frame' compising the amalgamated tip priors of the controlling and dependent character.
#' @details This function amalgamates two seperate sets of tip priors, corresponding to the controlling and dependent character respectively, into a single set of tip priors corresponding to a Structured Markov Model (SMM) equipped with hidden states (see Tarasov 2019).
#' @references Tarasov, S., 2019. Integration of anatomy ontologies and evo-devo using structured Markov models suggests a new framework for modeling discrete phenotypic traits. Systematic biology, 68(5), pp.698-716.
#' @examples
#' ## Load data
#' data(vert_data)
#' head(vert_data$morph)
#' tp <- get_tip_priors(vert_data$morph, extra_state = F)
#' tp_SMM <- amal_tip_priors(tp[[1]], tp[[2]], type = "SMM")
#' colnames(tp_SMM) <- c("aA", "aP", "pA", "pP")
#' tp_ED <- amal_tip_priors(tp[[1]], tp[[2]], type = "ED")
#' colnames(tp_ED) <- c("bone absent", "secondary osteons absent", "secondary osteons present")
#' ## Get SMM using rphenoscate
#' remotes::install_github("uyedaj/rphenoscate")
#' library(rphenoscate)
#' c1 <- matrix(c(-1, 1, 1, -1), 2, 2, byrow = TRUE, dimnames = list(c("a", "p"), c("a", "p")))
#' c2 <- matrix(c(-2, 2, 2, -2), 2, 2, byrow = TRUE, dimnames = list(c("A", "P"), c("A", "P")))
#' SMM_ind <- amaSMM_2Q(c1, c2, controlling.state = NULL, diag.as = 0)
#' ED <- amaED(c1, c2, diag.as = 0)
#' ## conduct ancestral state analysis using phytools and plot.
#' fitSMM <- fitMk(tree = vert_data, x = tp_SMM, model = SMM_ind)
#' fitED <- fitMk(tree = vert_data, x = tp_ED, model = ED)
#' ancSMM <- ancr(fitSMM)
#' ancED <- ancr(fitED)
#' plot(ancSMM, legend = "topleft")
#' ## Collapse hidden states to observed states and plot
#' ancSMM$ace <- as.matrix(data.frame("bone absent" = ancSMM$ace[, 1] + ancSMM$ace[, 2], "secondary osteons absent" = ancSMM$ace[, 3], "secondary osteons present" = ancSMM$ace[, 4]))
#' attributes(ancSMM)$data <- as.matrix(data.frame("bone absent" = tp_SMM[, 1] + tp_SMM[, 2], "secondary osteons absent" = tp_SMM[, 3], "secondary osteons present" = tp_SMM[, 4]))
#' plot(ancSMM, legend = "topleft")
#' ## plot ED model
#' plot(ancED, legend = "topleft")
#' @export

amal_tip_priors <- function(tp_1, tp_2, type = "SMM") {
    if (all(rownames(tp_1) != rownames(tp_2))) {
        stop("rownames for tp_1 and tp_2 differ!")
    }
    if (is.null(colnames(tp_1))) {
        colnames(tp_1) <- 1:ncol(tp_1)
    }
    if (is.null(colnames(tp_2))) {
        colnames(tp_2) <- 1:ncol(tp_2)
    }
    result <- matrix(0, nrow(tp_1), ncol(tp_1) * ncol(tp_2))
    col_n <- 1
    c_names <- character()
    for (i in 1:ncol(tp_1)) {
        result[, col_n:(col_n - 1 + ncol(tp_2))] <- tp_1[, i] * tp_2
        c_names <- c(c_names, paste(colnames(tp_1)[[i]], colnames(tp_2), sep = ""))
        col_n <- col_n + ncol(tp_2)
    }
    colnames(result) <- c_names
    rownames(result) <- rownames(tp_1)
    if (type == "ED") {
        absent <- rowSums(result[, 1:ncol(tp_2)])
        absent[which(absent > 1)] <- 1
        names(absent) <- rownames(tp_1)
        result <- as.matrix(cbind(data.frame("absent" = absent), result[, (ncol(tp_2) + 1):ncol(result)]))
    }
    return(result)
}

#' Get a contrast matrix
#'
#' Automatically extracts a contrast matrix from categorical data.
#'
#' @param morph A character vector, matrix, list or data.frame containing
#' categorical data (e.g. morphological characters).
#'
#' @return A contrast matrix suitable for use with phangorn::phyDat().
#'
#' @details
#' Supports standard categorical states (e.g. 0, 1, 2), missing data
#' (?, -), polymorphisms (e.g. (01), 0/1) and uncertainties (e.g. {01}).
#'
#' @export

get_contrast <- function(morph) {
    # Convert input to a matrix
    if (is.vector(morph) && !is.list(morph)) {
        morph <- as.data.frame(morph)
    } else if (is.list(morph) && !is.data.frame(morph)) {
        morph <- as.data.frame(morph)
        morph <- t(morph)
    }

    morph <- as.matrix(morph)
    storage.mode(morph) <- "character"

    if (length(morph) == 0 || ncol(morph) == 0) {
        stop("Input contains no characters.")
    }

    # Extract unique symbols
    symbols <- unique(as.vector(morph))
    symbols <- symbols[!is.na(symbols)]

    # Identify missing data
    missing <- symbols %in% c("?", "-")

    # Parse symbols into their constituent states
    parse_states <- function(x) {
        if (is.na(x) || x %in% c("?", "-")) {
            return(character(0))
        }

        x <- gsub("\\s+", "", x)

        # Remove polymorphism / uncertainty delimiters
        if ((startsWith(x, "(") && endsWith(x, ")")) ||
            (startsWith(x, "{") && endsWith(x, "}"))) {
            x <- substring(x, 2, nchar(x) - 1)
        }

        # Split slash-separated states
        if (grepl("/", x, fixed = TRUE)) {
            states <- strsplit(x, "/", fixed = TRUE)[[1]]
        } else {
            # Single-character state coding
            states <- strsplit(x, "")[[1]]
        }

        if (any(states == "")) {
            stop("Invalid character state: ", x)
        }

        states
    }

    parsed <- lapply(symbols, parse_states)

    # Identify all observed states
    all_states <- unique(unlist(parsed))
    all_states <- all_states[nzchar(all_states)]

    if (length(all_states) == 0) {
        stop("No character states found; input may contain only missing data.")
    }

    # Construct contrast matrix
    contrast <- matrix(
        0,
        nrow = length(symbols),
        ncol = length(all_states),
        dimnames = list(symbols, all_states)
    )

    for (i in seq_along(symbols)) {
        if (missing[i]) {
            contrast[i, ] <- 1
        } else {
            contrast[i, parsed[[i]]] <- 1
        }
    }

    return(contrast)
}
#' Get a contrast matrix
#'
#' Automatically extracts a contrast matrix from categorical data.
#'
#' @param morph A character vector, matrix, list or data.frame containing
#' categorical data (e.g. morphological characters).
#'
#' @return A contrast matrix suitable for use with phangorn::phyDat().
#'
#' @details
#' Supports standard categorical states, missing data, polymorphisms
#' and uncertainties.
#'
#' State encoding:
#' \itemize{
#'   \item Single states: 0, 1, 2, 10, 21
#'   \item Missing data: ?, -, NA, NaN
#'   \item Polymorphisms: (01), (012), (10 21), 0/1, 10/21
#'   \item Uncertainties: {01}, {012}, {10 21}, {10/21}
#' }
#'
#' Within parentheses or braces, concatenated digits are interpreted
#' individually. Thus (012) represents states 0, 1 and 2, whereas
#' (10 21) represents states 10 and 21.
#'
#' @export
get_contrast <- function(morph) {
    # Convert input to a matrix
    if (is.data.frame(morph)) {
        morph <- as.matrix(morph)
    } else if (is.matrix(morph)) {
        morph <- morph
    } else if (is.list(morph)) {
        morph <- t(as.matrix(as.data.frame(
            morph,
            stringsAsFactors = FALSE
        )))
    } else if (is.atomic(morph)) {
        morph <- as.matrix(morph)
    } else {
        stop("Unsupported input type.")
    }

    # Convert all values to character
    storage.mode(morph) <- "character"

    if (length(morph) == 0 || ncol(morph) == 0) {
        stop("Input contains no characters.")
    }

    # Standardise symbols
    symbols <- as.vector(morph)

    symbols <- vapply(symbols, function(x) {
        if (is.na(x)) {
            return("NA")
        }

        x <- trimws(x)

        if (tolower(x) %in% c("na")) {
            return("NA")
        }

        if (tolower(x) %in% c("nan")) {
            return("NaN")
        }

        x
    }, character(1))

    symbols <- unique(symbols)

    # Identify missing data
    is_missing <- function(x) {
        x %in% c("?", "-", "NA", "NaN")
    }

    # Parse individual symbols into their constituent states
    parse_states <- function(x) {
        if (is_missing(x)) {
            return(character(0))
        }

        # Identify whether the symbol is enclosed in parentheses or braces
        grouped <- (
            (startsWith(x, "(") && endsWith(x, ")")) ||
                (startsWith(x, "{") && endsWith(x, "}"))
        )

        if (grouped) {
            x <- substring(x, 2, nchar(x) - 1)
        }

        x <- trimws(x)

        if (nchar(x) == 0) {
            stop("Empty character state encountered.")
        }

        # Explicitly separated states (e.g. 10/21 or 10 21)
        if (grepl("[/[:space:]]", x)) {
            states <- strsplit(
                x,
                "[/[:space:]]+",
                perl = TRUE
            )[[1]]
        } else if (grouped) {
            # Concatenated states inside brackets are interpreted as
            # individual single-digit states (e.g. 012 -> 0, 1, 2)
            states <- strsplit(x, "")[[1]]
        } else {
            # An ungrouped, unseparated symbol is a single state
            states <- x
        }

        if (any(states == "")) {
            stop("Invalid character state: ", x)
        }

        states
    }

    # Parse all symbols
    parsed <- lapply(symbols, parse_states)

    # Extract all unique states
    all_states <- unique(unlist(parsed))
    all_states <- all_states[!is.na(all_states) & nzchar(all_states)]

    if (length(all_states) == 0) {
        stop("No character states found; input may contain only missing data.")
    }

    # Construct contrast matrix
    contrast <- matrix(
        0,
        nrow = length(symbols),
        ncol = length(all_states),
        dimnames = list(symbols, all_states)
    )

    for (i in seq_along(symbols)) {
        if (is_missing(symbols[i])) {
            # Missing data: all states are possible
            contrast[i, ] <- 1
        } else {
            # Set represented states to 1
            contrast[i, parsed[[i]]] <- 1
        }
    }

    return(contrast)
}

#' Generate a uniform node calibration
#'
#' Constructs a uniform node calibration with a hard minimum and
#' hard maximum age.
#'
#' @param age_min Hard minimum fossil calibration.
#' @param age_max Hard maximum fossil calibration.
#'
#' @return An object of class `"timescale_calibration"`.
#'
#' @examples
#' ## Uniform calibration between 457.5 Ma and 636.1 Ma.
#'
#' calib <- uniform_calib(
#'     age_min = 457.5,
#'     age_max = 636.1
#' )
#'
#' plot(calib, xlim = c(400, 700))
#'
#' @export
uniform_calib <- function(age_min,
                          age_max) {
    if (age_min >= age_max) {
        stop("'age_min' must be less than 'age_max'.")
    }

    structure(
        list(
            distribution = "uniform",
            age_min = age_min,
            age_max = age_max
        ),
        class = "timescale_calibration"
    )
}


#' Generate an exponential node calibration
#'
#' Constructs an exponential node calibration using either a hard
#' minimum and soft maximum, or directly specified rate parameter.
#'
#' @param age_min Hard minimum fossil calibration.
#' @param age_max Soft maximum fossil calibration. If supplied,
#'   the rate parameter is calculated.
#' @param rate Exponential rate parameter. If supplied, age_max is
#'   calculated from the specified cumulative probability.
#' @param position Cumulative probability associated with the soft
#'   maximum age. Defaults to 0.95.
#'
#' @return An object of class "timescale_calibration".
#'
#' @export

exp_calib <- function(age_min,
                      age_max = NULL,
                      rate = NULL,
                      position = 0.95) {
    # Validate inputs
    if (length(age_min) != 1 || !is.finite(age_min)) {
        stop("'age_min' must be a single finite value.")
    }

    if (length(position) != 1 ||
        !is.finite(position) ||
        position <= 0 ||
        position >= 1) {
        stop("'position' must lie between 0 and 1.")
    }

    # Calculate rate from minimum and maximum ages
    if (is.null(rate)) {
        if (is.null(age_max) ||
            length(age_max) != 1 ||
            !is.finite(age_max) ||
            age_min >= age_max) {
            stop("A valid 'age_max' must be supplied when 'rate' is NULL.")
        }

        rate <- -log(1 - position) / (age_max - age_min)
    } else {
        # Calculate soft maximum from rate
        if (length(rate) != 1 || !is.finite(rate) || rate <= 0) {
            stop("'rate' must be positive.")
        }

        age_max <- age_min - log(1 - position) / rate
    }

    structure(
        list(
            distribution = "exponential",
            age_min = age_min,
            age_max = age_max,
            position = position,
            rate = rate
        ),
        class = "timescale_calibration"
    )
}

#' Generate a gamma node calibration
#'
#' Constructs a gamma node calibration using either a hard minimum
#' and soft maximum, or directly specified gamma shape and rate
#' parameters.
#'
#' @param age_min Hard minimum fossil calibration.
#' @param age_max Soft maximum fossil calibration. If supplied,
#'   the rate parameter is estimated.
#' @param shape Gamma shape parameter.
#' @param rate Gamma rate parameter. If supplied, age_max is
#'   calculated from the specified cumulative probability.
#' @param position Cumulative probability associated with the soft
#'   maximum age. Defaults to 0.95.
#'
#' @return An object of class "timescale_calibration".
#'
#' @export

gamma_calib <- function(age_min,
                        age_max = NULL,
                        shape,
                        rate = NULL,
                        position = 0.95) {
    # Validate inputs
    if (length(age_min) != 1 || !is.finite(age_min)) {
        stop("'age_min' must be a single finite value.")
    }

    if (length(shape) != 1 || !is.finite(shape) || shape <= 0) {
        stop("'shape' must be positive.")
    }

    if (length(position) != 1 ||
        !is.finite(position) ||
        position <= 0 ||
        position >= 1) {
        stop("'position' must lie between 0 and 1.")
    }

    # Estimate rate from minimum and maximum ages
    if (is.null(rate)) {
        if (is.null(age_max) ||
            length(age_max) != 1 ||
            !is.finite(age_max) ||
            age_min >= age_max) {
            stop("A valid 'age_max' must be supplied when 'rate' is NULL.")
        }

        target <- age_max - age_min

        objective <- function(rate) {
            pgamma(target, shape = shape, rate = rate) - position
        }

        lower <- 1e-12

        if (objective(lower) > 0) {
            stop("Could not bracket the root.")
        }

        upper <- 1

        while (objective(upper) < 0) {
            upper <- upper * 2

            if (!is.finite(upper)) {
                stop("Could not bracket the root.")
            }
        }

        rate <- uniroot(
            objective,
            interval = c(lower, upper)
        )$root
    } else {
        # Calculate soft maximum from shape and rate
        if (length(rate) != 1 || !is.finite(rate) || rate <= 0) {
            stop("'rate' must be positive.")
        }

        age_max <- age_min + qgamma(
            position,
            shape = shape,
            rate = rate
        )
    }

    structure(
        list(
            distribution = "gamma",
            age_min = age_min,
            age_max = age_max,
            position = position,
            rate = rate,
            shape = shape
        ),
        class = "timescale_calibration"
    )
}


# Get the mean of a calibration distribution
# Internal helper function.
.calibration_mean <- function(x) {
    switch(x$distribution,
        exponential = x$age_min + 1 / x$rate,
        gamma = x$age_min + x$shape / x$rate
    )
}

# Get the standard deviation of a calibration distribution
# Internal helper function.

.calibration_sd <- function(x) {
    switch(x$distribution,
        exponential = 1 / x$rate,
        gamma = sqrt(x$shape) / x$rate
    )
}

#' Print a node calibration
#'
#' Prints a summary of a node calibration, including its parameters
#' and summary statistics.
#'
#' @param x An object of class `"timescale_calibration"`.
#' @param digits Number of significant digits to print.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return The calibration object, invisibly.
#'
#' @export

print.timescale_calibration <- function(x, digits = 3, ...) {
    cat(
        switch(x$distribution,
            exponential = "Exponential node calibration\n",
            gamma = "Gamma node calibration\n",
            uniform = "Uniform node calibration\n"
        )
    )

    cat("\n")

    cat(sprintf("Hard minimum : %.*f Ma\n", digits, x$age_min))

    if (x$distribution == "uniform") {
        cat(sprintf("Hard maximum : %.*f Ma\n", digits, x$age_max))
    } else {
        cat(sprintf("Soft maximum : %.*f Ma\n", digits, x$age_max))
        cat(sprintf("Position     : %.*f\n", digits, x$position))
    }

    if (x$distribution == "gamma") {
        cat(sprintf("Shape        : %.*f\n", digits, x$shape))
    }

    if (x$distribution != "uniform") {
        cat(sprintf("Rate         : %.*f\n", digits, x$rate))
    }

    cat(sprintf(
        "Mean         : %.*f Ma\n",
        digits, .calibration_mean(x)
    ))

    cat(sprintf(
        "SD           : %.*f My\n",
        digits, .calibration_sd(x)
    ))

    invisible(x)
}

#' Evaluate the probability density of a node calibration
#'
#' Evaluates the probability density function of a node calibration at
#' one or more ages.
#'
#' @param x An object of class `"timescale_calibration"`.
#' @param age A numeric vector of ages (Ma).
#' @param log Logical. Should the log-density be returned?
#' @param ... Further arguments passed to or from other methods.
#'
#' @return A numeric vector of probability densities.
#'
#' @export

density.timescale_calibration <- function(x,
                                          age,
                                          log = FALSE,
                                          ...) {
    age <- as.numeric(age)

    density <- switch(x$distribution,
        exponential =
            dexp(
                age - x$age_min,
                rate = x$rate,
                log = log
            ),
        gamma =
            dgamma(
                age - x$age_min,
                shape = x$shape,
                rate = x$rate,
                log = log
            ),
        uniform =
            dunif(
                age,
                min = x$age_min,
                max = x$age_max,
                log = log
            )
    )

    density[age < x$age_min] <- if (log) -Inf else 0

    density
}

#' Format a node calibration for MrBayes
#'
#' Converts a node calibration to the corresponding MrBayes
#' calibration distribution.
#'
#' @param x An object.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return A character string containing the corresponding MrBayes
#' calibration distribution.
#'
#' @examples
#' calib <- gamma_calib(
#'     age_min = 457.5,
#'     age_max = 636.1,
#'     shape = 2
#' )
#'
#' format_mrbayes(calib)
#'
#' calib <- exp_calib(
#'     age_min = 457.5,
#'     age_max = 636.1
#' )
#'
#' format_mrbayes(calib)
#'
#' calib <- uniform_calib(
#'     age_min = 457.5,
#'     age_max = 636.1
#' )
#'
#' format_mrbayes(calib)
#' @export

format_mrbayes <- function(x, ...) {
    UseMethod("format_mrbayes")
}

#' @export
format_mrbayes.timescale_calibration <- function(x, ...) {
    switch(x$distribution,
        exponential =
            sprintf(
                "offsetexponential(%g,%g)",
                x$age_min,
                x$rate
            ),
        gamma =
            sprintf(
                "offsetgamma(%g,%g,%g)",
                x$age_min,
                x$shape,
                x$rate
            ),
        uniform =
            sprintf(
                "uniform(%g,%g)",
                x$age_min,
                x$age_max
            )
    )
}


#' Plot a node calibration
#'
#' Plots the probability density of a node calibration.
#'
#' @param x An object of class `"timescale_calibration"`.
#' @param from Lower age limit. Defaults to the hard minimum age.
#' @param to Upper age limit. Defaults to the 99.9th percentile of the
#' calibration distribution.
#' @param n Number of points used to draw the curve.
#' @param ... Further graphical arguments passed to [plot()].
#'
#' @return Invisibly returns `x`.
#'
#' @export

plot.timescale_calibration <- function(x,
                                       from = x$age_min,
                                       to = NULL,
                                       n = 1000,
                                       ...) {
    if (is.null(to)) {
        to <- switch(x$distribution,
            exponential =
                x$age_min +
                    qexp(
                        0.999,
                        rate = x$rate
                    ),
            gamma =
                x$age_min +
                    qgamma(
                        0.999,
                        shape = x$shape,
                        rate = x$rate
                    ),
            uniform =
                x$age_max +
                    0.05 * (x$age_max - x$age_min),
            stop(
                sprintf(
                    "Unknown calibration distribution '%s'.",
                    x$distribution
                )
            )
        )
    }

    if (x$distribution == "uniform") {
        height <- 1 / (x$age_max - x$age_min)

        plot(
            c(from, to),
            c(0, height),
            type = "n",
            xlab = "Age (Ma)",
            ylab = "Density",
            ...
        )

        segments(
            x$age_min,
            height,
            x$age_max,
            height
        )

        segments(
            x$age_min,
            0,
            x$age_min,
            height
        )

        segments(
            x$age_max,
            height,
            x$age_max,
            0
        )
    } else {
        age <- seq(from, to, length.out = n)

        plot(
            age,
            density(x, age),
            type = "l",
            xlab = "Age (Ma)",
            ylab = "Density",
            ...
        )
    }

    abline(v = x$age_min, lty = 2)
    abline(v = x$age_max, lty = 3)

    invisible(x)
}

#' Summarise a node calibration
#'
#' Prints a summary of a node calibration, including its parameters
#' and summary statistics.
#'
#' @param object An object of class `"timescale_calibration"`.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return The calibration object, invisibly.
#'
#' @export

summary.timescale_calibration <- function(object, ...) {
    print(object, ...)
}

#' Quantiles of a node calibration
#'
#' Computes quantiles of a node calibration distribution.
#'
#' @param x An object of class `"timescale_calibration"`.
#' @param probs Numeric vector of probabilities.
#' @param ... Further arguments passed to or from other methods.
#'
#' @return A numeric vector of quantiles (Ma).
#'
#' @export

quantile.timescale_calibration <- function(x,
                                           probs = c(0, 0.25, 0.5, 0.75, 1),
                                           ...) {
    if (any(probs < 0 | probs > 1)) {
        stop("'probs' must lie between 0 and 1.")
    }

    q <- switch(x$distribution,
        exponential =
            x$age_min +
                qexp(probs, rate = x$rate),
        gamma =
            x$age_min +
                qgamma(
                    probs,
                    shape = x$shape,
                    rate = x$rate
                ),
        uniform =
            qunif(
                probs,
                min = x$age_min,
                max = x$age_max
            )
    )

    names(q) <- paste0(probs * 100, "%")

    q
}


#' Remove partition information
#'
#' Concatenate all partitions in a \code{"multi_nexdat"} object into a
#' single unpartitioned \code{"nexdat"} object.
#'
#' @param x An object of class \code{"multi_nexdat"}.
#'
#' @return An object of class \code{"nexdat"} in which all partitions have
#' been concatenated into a single character matrix.
#'
#' @details
#' This function removes partition structure from a
#' \code{"multi_nexdat"} object by concatenating sequences across all
#' partitions for each taxon.
#'
#' Taxa absent from a partition are automatically padded with missing
#' data characters (\code{"?"}) to preserve alignment length.
#'
#' Partition metadata stored in the \code{"part.info"} attribute are
#' discarded.
#'
#' @examples
#' data(Lavoue2016)
#'
#' x <- cat_data(
#'     Lavoue2016$standard,
#'     Lavoue2016$dna,
#'     use.part.info = TRUE
#' )
#'
#' y <- remove_part_info(x)
#'
#' class(y)
#'
#' @export

remove_part_info <- function(x) {
    if (!inherits(x, "multi_nexdat")) {
        stop("Object is not class 'multi_nexdat'")
    }

    taxa <- sort(unique(unlist(lapply(x, names))))

    out <- vector("list", length(taxa))

    names(out) <- taxa

    for (tx in taxa) {
        seqx <- character()

        for (i in seq_along(x)) {
            part <- x[[i]]

            # partition length
            part_length <- length(part[[1]])

            if (is.null(part[[tx]])) {
                seqx <- c(
                    seqx,
                    rep("?", part_length)
                )
            } else {
                seqx <- c(
                    seqx,
                    part[[tx]]
                )
            }
        }

        out[[tx]] <- seqx
    }

    # remove partition metadata
    attr(out, "part.info") <- NULL

    class(out) <- c("nexdat", "list")

    return(out)
}

#' Drop OTUs from a phylogenetic dataset
#'
#' Remove one or more OTUs (taxa) from a \code{"nexdat"} or
#' \code{"multi_nexdat"} object.
#'
#' @param x An object of class \code{"nexdat"} or
#' \code{"multi_nexdat"}.
#'
#' @param taxa A character vector of taxon names to remove.
#'
#' @return An object of the same class as \code{x} with the specified
#' taxa removed.
#'
#' @details
#' This function removes OTUs from phylogenetic character matrices while
#' preserving partition structure and metadata.
#'
#' For objects of class \code{"multi_nexdat"}, taxa are removed from all
#' partitions simultaneously. Partition metadata stored in the
#' \code{"part.info"} attribute are retained.
#'
#' Taxa names must exactly match those present in the dataset.
#'
#' @examples
#' data(Lavoue2016)
#'
#' x <- cat_data(
#'     Lavoue2016$standard,
#'     Lavoue2016$dna,
#'     use.part.info = TRUE
#' )
#'
#' ## Remove taxa
#' y <- drop_otus(
#'     x,
#'     taxa = c("Danio_rerio", "Esox_lucius")
#' )
#'
#' summary(y)
#'
#' @export
#'
drop_otus <- function(x, taxa) {
    if (!inherits(x, c("nexdat", "multi_nexdat"))) {
        stop("Object must be class 'nexdat' or 'multi_nexdat'")
    }

    taxa <- unique(taxa)

    # ------------------------------------------------------------
    # SINGLE nexdat
    # ------------------------------------------------------------

    if (inherits(x, "nexdat")) {
        keep <- !(names(x) %in% taxa)

        x <- x[keep]

        return(x)
    }

    # ------------------------------------------------------------
    # MULTI nexdat
    # ------------------------------------------------------------

    out <- lapply(x, function(part) {
        keep <- !(names(part) %in% taxa)

        part[keep]
    })

    # preserve metadata
    names(out) <- names(x)

    class(out) <- class(x)

    attr(out, "part.info") <- attr(x, "part.info")

    return(out)
}

#' Keep OTUs in a phylogenetic dataset
#'
#' Retain one or more OTUs (taxa) from a \code{"nexdat"} or
#' \code{"multi_nexdat"} object while removing all others.
#'
#' @param x An object of class \code{"nexdat"} or
#' \code{"multi_nexdat"}.
#'
#' @param taxa A character vector of taxon names to retain.
#'
#' @return An object of the same class as \code{x} containing only the
#' specified taxa.
#'
#' @details
#' This function subsets phylogenetic character matrices to a specified
#' set of OTUs while preserving partition structure and metadata.
#'
#' For objects of class \code{"multi_nexdat"}, taxa are retained across
#' all partitions simultaneously. Partition metadata stored in the
#' \code{"part.info"} attribute are retained.
#'
#' Taxa names must exactly match those present in the dataset.
#'
#' @examples
#' data(Lavoue2016)
#'
#' x <- cat_data(
#'     Lavoue2016$standard,
#'     Lavoue2016$dna,
#'     use.part.info = TRUE
#' )
#'
#' ## Retain a subset of taxa
#' y <- keep_otus(
#'     x,
#'     taxa = c("Danio_rerio", "Esox_lucius")
#' )
#'
#' summary(y)
#'
#' @export
#'
keep_otus <- function(x, taxa) {
    if (!inherits(x, c("nexdat", "multi_nexdat"))) {
        stop("Object must be class 'nexdat' or 'multi_nexdat'")
    }

    taxa <- unique(taxa)

    if (inherits(x, "nexdat")) {
        return(x[names(x) %in% taxa])
    }

    out <- lapply(x, function(part) {
        part[names(part) %in% taxa]
    })

    names(out) <- names(x)

    class(out) <- class(x)

    attr(out, "part.info") <- attr(x, "part.info")

    return(out)
}

#' Write phylogenetic data to a Nexus file
#'
#' Export a \code{"nexdat"} or \code{"multi_nexdat"} object to a
#' Nexus-formatted alignment file.
#'
#' @param x An object of class \code{"nexdat"} or
#' \code{"multi_nexdat"}.
#'
#' @param file Character string giving the output file name.
#'
#' @param separate.files Logical. If \code{TRUE}, each partition is
#' written to a separate Nexus file. If \code{FALSE}, all partitions are
#' written to a single combined Nexus file using mixed datatype format.
#'
#' @param append.partition.labels Logical. If \code{TRUE}, partition
#' names are written as Nexus comments before each partition block in
#' interleaved output.
#'
#' @param format Character string specifying the Nexus format. Either "simple" (default) or "mesquite".
#'
#' @return Invisibly returns the output file path(s).
#'
#' @details
#' This function writes phylogenetic character matrices in standard
#' Nexus format with support for partitioned and mixed datatype datasets.
#'
#' For objects of class \code{"multi_nexdat"}, partitions are written
#' using partition-wise interleaving, where each partition is output as
#' a separate alignment block within the Nexus matrix.
#'
#' Partition datatypes are obtained from the
#' \code{"part.info"} attribute and are automatically written using
#' Nexus mixed datatype syntax.
#'
#' Taxa absent from individual partitions are automatically padded with
#' missing data characters (\code{"?"}) to preserve matrix dimensions.
#'
#' When \code{separate.files = TRUE}, one Nexus file is written per
#' partition using the partition names stored in the object.
#'
#' @examples
#' data(Lavoue2016)
#'
#' ## Create partitioned dataset
#' x <- cat_data(
#'     Lavoue2016$standard,
#'     Lavoue2016$dna,
#'     use.part.info = TRUE
#' )
#'
#' ## Write combined Nexus file
#' \dontrun{
#' write_nexdat(
#'     x,
#'     file = "combined_data.nex"
#' )
#' }
#'
#' ## Write one Nexus file per partition
#' \dontrun{
#' write_nexdat(
#'     x,
#'     file = "partitioned_data.nex",
#'     separate.files = TRUE
#' )
#' }
#'
#' @export
#'
#'
write_nexdat <- function(x,
                         file = "output.nex",
                         separate.files = FALSE,
                         append.partition.labels = TRUE,
                         format = c("simple", "mesquite")) {
    output.format <- match.arg(
        tolower(format),
        choices = c("simple", "mesquite")
    )

    if (!inherits(x, c("nexdat", "multi_nexdat"))) {
        stop("Object must be class 'nexdat' or 'multi_nexdat'")
    }

    # ------------------------------------------------------------
    # Helper function to guess datatype.
    # ------------------------------------------------------------

    guess_datatype <- function(dat) {
        chars <- tolower(unlist(dat))

        chars <- chars[
            !(chars %in% c("?", "-", "n", "x"))
        ]

        if (length(chars) == 0) {
            return("standard")
        }

        # remove polymorphism notation
        chars <- gsub("[(){} ]", "", chars)

        # morphology
        if (all(grepl("^[0-9]+$", chars))) {
            return("standard")
        }

        # DNA/RNA
        dna_chars <- c(
            "a", "c", "g", "t", "u",
            "r", "y", "m", "k", "s", "w",
            "b", "d", "h", "v"
        )

        if (all(chars %in% dna_chars)) {
            if ("u" %in% chars) {
                return("rna")
            }

            return("dna")
        }

        return("protein")
    }

    # ------------------------------------------------------------
    # Helper function for writing a single nexus file
    # ------------------------------------------------------------

    write_single_nexus <- function(dat,
                                   outfile,
                                   datatype = guess_datatype(x),
                                   partition_name = NULL) {
        taxa <- names(dat)

        ntax <- length(dat)
        nchar <- length(dat[[1]])

        seqs <- lapply(dat, paste0, collapse = "")

        con <- file(outfile, open = "w")

        on.exit(close(con))

        cat("#NEXUS\n", file = con)

        cat(
            paste0(
                "[Data written by write_nexdat, ",
                Sys.time(),
                "]\n"
            ),
            file = con
        )

        cat("BEGIN DATA;\n", file = con)

        cat(
            paste0(
                "  DIMENSIONS NTAX=",
                ntax,
                " NCHAR=",
                nchar,
                ";\n"
            ),
            file = con
        )

        cat(
            paste0(
                "  FORMAT DATATYPE=",
                datatype,
                " MISSING=? GAP=- INTERLEAVE=no;\n"
            ),
            file = con
        )

        cat("  MATRIX\n", file = con)

        if (!is.null(partition_name) &&
            append.partition.labels) {
            cat(
                paste0("[", partition_name, "]\n"),
                file = con
            )
        }

        for (tx in taxa) {
            cat(
                sprintf(
                    "    %-30s %s\n",
                    tx,
                    seqs[[tx]]
                ),
                file = con
            )
        }

        cat("  ;\n", file = con)
        cat("END;\n", file = con)
    }

    # ------------------------------------------------------------
    # Helper function for writing a MESQUITE nexus file
    # ------------------------------------------------------------

    write_mesquite_partition <- function(con,
                                         dat,
                                         all_taxa,
                                         partition_name,
                                         datatype) {
        nchar <- length(dat[[1]])

        cat("BEGIN CHARACTERS;\n", file = con)

        cat(
            paste0(
                "\tTITLE '",
                partition_name,
                "';\n"
            ),
            file = con
        )

        cat(
            paste0(
                "\tDIMENSIONS NCHAR=",
                nchar,
                ";\n"
            ),
            file = con
        )

        datatype <- tolower(datatype)

        if (datatype %in% c("morph", "standard")) {
            symbols <- get_symbols(dat)

            cat(
                paste0(
                    '\tFORMAT DATATYPE = STANDARD RESPECTCASE GAP = - MISSING = ? SYMBOLS = " ',
                    symbols,
                    '";\n'
                ),
                file = con
            )
        } else {
            cat(
                paste0(
                    "\tFORMAT DATATYPE=",
                    toupper(datatype),
                    " GAP=- MISSING=?;\n"
                ),
                file = con
            )
        }

        cat("\tMATRIX\n", file = con)

        for (tx in all_taxa) {
            if (is.null(dat[[tx]])) {
                seqx <- paste0(
                    rep("?", nchar),
                    collapse = ""
                )
            } else {
                seqx <- paste0(
                    dat[[tx]],
                    collapse = ""
                )
            }

            cat(
                sprintf(
                    "\t%-30s %s\n",
                    tx,
                    seqx
                ),
                file = con
            )
        }

        cat("\n;\n\nEND;\n\n", file = con)
    }

    # ------------------------------------------------------------
    # Helper function for writing a MESQUITE taxa
    # ------------------------------------------------------------

    write_mesquite_taxa <- function(con, taxa) {
        cat("BEGIN TAXA;\n", file = con)

        cat("\tTITLE Taxa;\n", file = con)

        cat(
            paste0(
                "\tDIMENSIONS NTAX=",
                length(taxa),
                ";\n"
            ),
            file = con
        )

        cat("\tTAXLABELS\n", file = con)

        cat(
            paste0(
                "\t\t",
                paste(taxa, collapse = " "),
                "\n"
            ),
            file = con
        )

        cat("\t;\n\nEND;\n\n", file = con)
    }


    # ------------------------------------------------------------
    # Helper function to determine symbols used in a standard matrix.
    # ------------------------------------------------------------

    get_symbols <- function(dat) {
        chars <- unlist(dat)

        # Remove polymorphism / uncertainty notation
        chars <- gsub("[(){}]", "", chars)

        # Split into individual symbols
        chars <- unlist(strsplit(paste(chars, collapse = ""), ""))

        # Remove missing, gaps and whitespace
        chars <- setdiff(chars, c("?", "-", " "))

        paste(sort(unique(chars)), collapse = " ")
    }


    # ------------------------------------------------------------
    # SINGLE nexdat OBJECT
    # ------------------------------------------------------------

    if (inherits(x, "nexdat")) {
        if (output.format == "simple") {
            write_single_nexus(
                dat = x,
                outfile = file,
                datatype = guess_datatype(x)
            )
        } else {
            con <- file(file, open = "w")
            on.exit(close(con))

            taxa <- names(x)

            cat("#NEXUS\n", file = con)

            cat(
                paste0(
                    "[written ",
                    base::format(
                        Sys.time(),
                        "%a %b %d %H:%M:%S %Z %Y"
                    ),
                    " by write_nexdat]\n\n"
                ),
                file = con
            )

            write_mesquite_taxa(con, taxa)

            write_mesquite_partition(
                con = con,
                dat = x,
                all_taxa = taxa,
                partition_name = deparse(substitute(x)),
                datatype = guess_datatype(x)
            )
        }

        return(invisible(file))
    }

    # ------------------------------------------------------------
    # MULTI nexdat OBJECT
    # ------------------------------------------------------------

    part_info <- attr(x, "part.info")

    if (is.null(part_info)) {
        part_info <- data.frame(
            partition = names(x),
            type = "dna",
            stringsAsFactors = FALSE
        )
    }

    # ------------------------------------------------------------
    # WRITE SEPARATE FILES
    # ------------------------------------------------------------

    if (separate.files) {
        for (i in seq_along(x)) {
            part_name <- names(x)[i]

            datatype <- part_info$type[
                match(part_name, part_info$partition)
            ]

            outfile <- paste0(
                tools::file_path_sans_ext(file),
                "_",
                part_name,
                ".nex"
            )

            write_single_nexus(
                dat = x[[i]],
                outfile = outfile,
                datatype = datatype,
                partition_name = part_name
            )
        }

        return(invisible(TRUE))
    }

    # ------------------------------------------------------------
    # WRITE COMBINED FILE
    # ------------------------------------------------------------

    taxa <- sort(unique(unlist(lapply(x, names))))

    # build combined partition-wise sequences
    combined <- list()

    for (tx in taxa) {
        combined[[tx]] <- list()

        for (i in seq_along(x)) {
            part <- x[[i]]

            if (is.null(part[[tx]])) {
                combined[[tx]][[i]] <- paste0(
                    rep("?", length(part[[1]])),
                    collapse = ""
                )
            } else {
                combined[[tx]][[i]] <- paste0(
                    part[[tx]],
                    collapse = ""
                )
            }
        }
    }

    # ------------------------------------------------------------
    # Calculate partition coordinates
    # ------------------------------------------------------------

    part_lengths <- vapply(
        x,
        function(z) length(z[[1]]),
        numeric(1)
    )

    starts <- cumsum(c(1, head(part_lengths, -1)))

    ends <- cumsum(part_lengths)

    datatype_string <- paste0(
        part_info$type,
        ":",
        starts,
        "-",
        ends,
        collapse = ", "
    )

    ntax <- length(taxa)
    nchar <- sum(part_lengths)

    # ----------------------------------------------------
    # Check if MESQUITE
    # ----------------------------------------------------

    if (output.format == "mesquite") {
        taxa <- sort(unique(unlist(lapply(x, names))))

        con <- file(file, open = "w")

        on.exit(close(con))

        cat("#NEXUS\n", file = con)

        cat(
            paste0(
                "[written ",
                format(
                    Sys.time(),
                    "%a %b %d %H:%M:%S %Z %Y"
                ),
                " by write_nexdat]\n\n"
            ),
            file = con
        )

        # TAXA block

        write_mesquite_taxa(con, taxa)

        # CHARACTER blocks

        for (i in seq_along(x)) {
            part_name <- names(x)[i]

            datatype <- part_info$type[
                match(
                    part_name,
                    part_info$partition
                )
            ]

            write_mesquite_partition(
                con = con,
                dat = x[[i]],
                all_taxa = taxa,
                partition_name = part_name,
                datatype = datatype
            )
        }

        return(invisible(file))
    }

    # ------------------------------------------------------------
    # Open file connection
    # ------------------------------------------------------------

    con <- file(file, open = "w")

    on.exit(close(con))

    # ------------------------------------------------------------
    # Write nexus header
    # ------------------------------------------------------------

    cat("#NEXUS\n", file = con)

    cat(
        paste0(
            "[Data written by write_nexdat, ",
            Sys.time(),
            "]\n"
        ),
        file = con
    )

    cat("BEGIN DATA;\n", file = con)

    cat(
        paste0(
            "  DIMENSIONS NTAX=",
            ntax,
            " NCHAR=",
            nchar,
            ";\n"
        ),
        file = con
    )

    cat(
        paste0(
            "  FORMAT DATATYPE=mixed(",
            datatype_string,
            ") MISSING=? GAP=- INTERLEAVE=yes;\n"
        ),
        file = con
    )

    cat("  MATRIX\n\n", file = con)

    # ------------------------------------------------------------
    # Partition-wise interleaving
    # ------------------------------------------------------------

    for (i in seq_along(x)) {
        part_name <- names(x)[i]

        if (append.partition.labels) {
            cat(
                paste0("[", part_name, "]\n"),
                file = con
            )
        }

        for (tx in taxa) {
            cat(
                sprintf(
                    "    %-30s %s\n",
                    tx,
                    combined[[tx]][[i]]
                ),
                file = con
            )
        }

        cat("\n", file = con)
    }

    # ------------------------------------------------------------
    # Close matrix
    # ------------------------------------------------------------

    cat("  ;\n", file = con)
    cat("END;\n", file = con)

    invisible(file)
}


#' Write phylogenetic data to a PHYLIP file
#'
#' Export a \code{"nexdat"} or \code{"multi_nexdat"} object to a
#' sequential PHYLIP-formatted alignment file.
#'
#' @param x An object of class \code{"nexdat"},
#'   \code{"multi_nexdat"}, or a list equivalent to the output of
#'   \code{ape::read.nexus.data()}.
#'
#' @param file Character string giving the output file name.
#'
#' @return Invisibly returns the output file path(s).
#'
#' @details
#' This function writes phylogenetic character matrices in sequential
#' PHYLIP format.
#'
#' Objects of class \code{"nexdat"} (or ordinary lists produced by
#' \code{ape::read.nexus.data()}) are written as a single PHYLIP file.
#'
#' Objects of class \code{"multi_nexdat"} are written as one PHYLIP file
#' per partition because the PHYLIP format does not support mixed
#' datatypes or partition definitions.
#'
#' Taxon names are written exactly as supplied and are not truncated.
#'
#' @examples
#' data(Lavoue2016)
#'
#' ## Single alignment
#' write_phylip(
#'     Lavoue2016$dna,
#'     file = "dna.phy"
#' )
#'
#' ## Partitioned dataset
#' x <- cat_data(
#'     Lavoue2016$standard,
#'     Lavoue2016$dna,
#'     use.part.info = TRUE
#' )
#'
#' write_phylip(
#'     x,
#'     file = "partitions.phy"
#' )
#'
#' @export
#'
write_phylip <- function(x,
                         file = "output.phy") {
    if (!inherits(x, c("nexdat", "multi_nexdat", "list"))) {
        stop(
            "Object must be class 'nexdat', 'multi_nexdat', or a list."
        )
    }

    # ------------------------------------------------------------
    # Helper function for writing a single PHYLIP file
    # ------------------------------------------------------------

    write_single_phylip <- function(dat, outfile) {
        taxa <- names(dat)

        ntax <- length(dat)
        nchar <- length(dat[[1]])

        seqs <- lapply(dat, paste0, collapse = "")

        con <- file(outfile, open = "w")

        on.exit(close(con))

        cat(
            sprintf(
                "%d %d\n",
                ntax,
                nchar
            ),
            file = con
        )

        for (tx in taxa) {
            cat(
                sprintf(
                    "%-30s %s\n",
                    tx,
                    seqs[[tx]]
                ),
                file = con
            )
        }
    }

    # ------------------------------------------------------------
    # SINGLE nexdat (or ordinary list)
    # ------------------------------------------------------------

    if (!inherits(x, "multi_nexdat")) {
        write_single_phylip(
            dat = x,
            outfile = file
        )

        return(invisible(file))
    }

    # ------------------------------------------------------------
    # MULTI nexdat
    # ------------------------------------------------------------

    outfiles <- character(length(x))

    for (i in seq_along(x)) {
        part_name <- names(x)[i]

        outfile <- paste0(
            tools::file_path_sans_ext(file),
            "_",
            part_name,
            ".phy"
        )

        write_single_phylip(
            dat = x[[i]],
            outfile = outfile
        )

        outfiles[i] <- outfile
    }

    invisible(outfiles)
}

#' Combine phylogenetic data partitions
#'
#' Concatenate phylogenetic character data from multiple partitions into a
#' single multi-partition object. Input data can include individual partitions
#' (lists of named character vectors) or existing objects of class
#' `nexdat` or `"multi_nexdat"`. Missing taxa are automatically padded with missing data
#' (`"?"`) so that all partitions contain the same set of OTUs.
#'
#' @param ... Two or more phylogenetic data objects. Inputs may be:
#' \itemize{
#'   \item lists of named character vectors (e.g. output from
#'   \code{ape::read.nexus.data()})
#'   \item objects of class \code{"nexdat"} or \code{"multi_nexdat"}
#' }
#'
#' @param use.part.info Logical. If \code{TRUE}, partition metadata are stored
#' in the returned object as the \code{"part.info"} attribute.
#'
#' @param part.names Optional character vector giving partition names. If not
#' supplied, partition names are inherited from the input object names.
#'
#' @return An object of class \code{"multi_nexdat"} containing one list per
#' partition. Partition metadata are stored in the \code{"part.info"}
#' attribute when \code{use.part.info = TRUE}.
#'
#' @details
#' This function is designed for combining phylogenetic datasets with partially
#' overlapping taxon sampling, such as AA, DNA and morphological partitions. Taxa absent from a partition are automatically coded as missing.
#'
#' Partition datatypes are automatically inferred where possible and currently
#' include:
#' \itemize{
#'   \item \code{"dna"}
#'   \item \code{"rna"}
#'   \item \code{"protein"}
#'   \item \code{"standard"}
#' }
#'
#' Existing \code{"multi_nexdat"} objects can be extended by supplying them as
#' inputs alongside additional partitions.
#'
#' Taxon names must match exactly across input datasets for sequences to be
#' combined correctly.
#'
#' @examples
#'
#' data(Lavoue2016)
#' combined_data <- cat_data(Lavoue2016$standard, Lavoue2016$dna, use.part.info = F)
#' ## Visualise
#' if (!require("BiocManager", quietly = TRUE)) {
#'     install.packages("BiocManager")
#' }
#' BiocManager::install("ComplexHeatmap")
#' library(ComplexHeatmap)
#' df <- t(as.data.frame(combined_data))
#' df <- tolower(df)
#' df[df == "?"] <- NA
#' df[df == "-"] <- NA
#' df[df == "n"] <- NA #
#' states <- as.character(na.omit(unique(as.character(df))))
#' cols <- rep("x", length(states))
#' names(cols) <- states
#' morph_states <- suppressWarnings(which(is.na(as.numeric(names(cols))) == F))
#' mol_states <- which(names(cols) %in% c("a", "c", "g", "t"))
#' cols[morph_states] <- hcl.colors(n = length(morph_states), palette = "Hawaii")
#' cols[mol_states] <- hcl.colors(n = length(mol_states), palette = "zissou")
#' cols[-c(mol_states, morph_states)] <- hcl.colors(n = length(cols[-c(mol_states, morph_states)]), palette = "Cividis")
#' Heatmap(df[, 1:1500], row_names_side = "left", col = cols, na_col = "white", name = "states")
#' @export

cat_data <- function(..., use.part.info = FALSE, part.names = NULL) {
    args <- list(...)
    arg_exprs <- as.list(substitute(list(...)))[-1]
    arg_names <- vapply(arg_exprs, deparse, character(1))

    # ------------------------------------------------------------
    # Flatten inputs
    # Allows mixing:
    # - single partitions (lists)
    # - multi_nexdat objects
    # ------------------------------------------------------------

    partitions <- list()
    inferred_names <- character()

    for (i in seq_along(args)) {
        obj <- args[[i]]
        obj_name <- arg_names[i]

        # Existing multi_nexdat object
        if (inherits(obj, "multi_nexdat")) {
            obj_parts <- obj

            # preserve existing partition names
            obj_part_names <- names(obj_parts)

            if (is.null(obj_part_names)) {
                obj_part_names <- paste0(obj_name, "_", seq_along(obj_parts))
            }

            partitions <- c(partitions, obj_parts)
            inferred_names <- c(inferred_names, obj_part_names)
        } else {
            # Single partition list
            partitions <- c(partitions, list(obj))
            inferred_names <- c(inferred_names, obj_name)
        }
    }

    # User-supplied names override inferred names
    if (!is.null(part.names)) {
        if (length(part.names) != length(partitions)) {
            stop("Length of 'part.names' must equal number of partitions.")
        }

        inferred_names <- part.names
    }

    # Ensure unique names
    inferred_names <- make.unique(inferred_names)

    # ------------------------------------------------------------
    # Get all taxa
    # ------------------------------------------------------------

    taxa <- sort(unique(unlist(lapply(partitions, names))))

    new_data <- vector("list", length(partitions))

    part.info <- data.frame(
        partition = character(length(partitions)),
        type = character(length(partitions)),
        stringsAsFactors = FALSE
    )

    # ------------------------------------------------------------
    # Process partitions
    # ------------------------------------------------------------

    for (i in seq_along(partitions)) {
        partitions[[i]] <- lapply(partitions[[i]], tolower)

        px <- unlist(partitions[[i]])

        # remove missing data
        px <- px[!(px %in% c("?", "n", "x", "-"))]

        # determine datatype
        if (length(px) == 0) {
            datatype <- "unknown"
        } else if (
            length(suppressWarnings(na.omit(as.numeric(px)))) / length(px) > 0.9
        ) {
            datatype <- "standard"
        } else if (
            length(px[px %in% c("a", "c", "g", "t", "u")]) / length(px) > 0.9
        ) {
            if ("u" %in% px) {
                datatype <- "rna"
            } else {
                datatype <- "dna"
            }
        } else {
            datatype <- "protein"
        }

        part.info$partition[i] <- inferred_names[i]
        part.info$type[i] <- datatype

        # align taxa
        new_part <- list()

        part_length <- length(partitions[[i]][[1]])

        for (tx in taxa) {
            if (is.null(partitions[[i]][[tx]])) {
                new_part[[tx]] <- rep("?", part_length)
            } else {
                new_part[[tx]] <- partitions[[i]][[tx]]
            }
        }

        new_data[[i]] <- new_part
    }

    names(new_data) <- inferred_names

    class(new_data) <- c("multi_nexdat", "list")

    # ------------------------------------------------------------
    # Store partition info
    # ------------------------------------------------------------

    if (use.part.info) {
        attr(new_data, "part.info") <- part.info
    } else {
        new_data <- remove_part_info(new_data)
    }

    return(new_data)
}


#' Calculate shared bipartitions between trees.
#'
#' Function to calculate the number of shared bipartitions between a reference tree and a single or multiple comparsion tree(s).
#' @param tree1 an object of class 'phylo'.
#' @param tree2 an object of class 'phylo' or 'multiPhylo'.
#' @details This is a symmetric measure and is closely related to the Robinson-Foulds distance.
#' @return A numeric value equal to the number of shared bipartitions between the two trees.
#' @references Robinson, D.F. and Foulds, L.R., 1981. Comparison of phylogenetic trees. Mathematical biosciences, 53(1-2), pp.131-147.
#' @examples
#' t1 <- rtree(20)
#' t2 <- rSPR(t1, 4)
#' SB(t1, t2)
#' @export

SB <- function(tree1, tree2) {
    tree1 <- unroot(tree1)
    tree2 <- unroot(tree2)
    RF <- RF.dist(tree1, tree2)
    part_all <- (Nnode(tree1) - 1) + (Nnode(tree2) - 1)
    return((part_all - RF) / 2)
}


#' Calculate unique bipartitions in a tree.
#'
#' Function to calculate the number of bipartitions in a reference tree, that are not found in a comparsion tree.
#' @param tree1 an object of class 'phylo'.
#' @param tree2 an object of class 'phylo'.
#' @details This is an asymmetric measure and is closely related to the Robinson-Foulds distance. UB(tree1, tree2) + UB(tree2, tree1) = RF.dist.
#' @return A numeric value equal to the number of  bipartitions between the two trees.
#' @references Robinson, D.F. and Foulds, L.R., 1981. Comparison of phylogenetic trees. Mathematical biosciences, 53(1-2), pp.131-147.
#' @examples
#' t1 <- rtree(20)
#' t2 <- rSPR(t1, 4)
#' UB(t1, t2)
#' @export

UB <- function(tree1, tree2) {
    tree1 <- unroot(tree1)
    tree2 <- unroot(tree2)
    RF <- RF.dist(tree1, tree2)
    part1 <- (Nnode(tree1) - 1)
    part2 <- (Nnode(tree2) - 1)
    part_all <- (Nnode(tree1) - 1) + (Nnode(tree2) - 1)
    SB <- ((part_all - RF) / 2)
    return(part1 - SB)
}


#' Calculate the likelihood of the 'total_garbage' model
#'
#' Function to calculate the likelihood of the 'total_garbage' model from Harmon (2019).
#' @importFrom ape rtree
#' @importFrom phytools sim.history fitMk
#' @param tip_states an object of class 'character'.
#' @details The 'total_garbage' model from Harmon (2019) is designed to test if your data provide no informatio about historical patterns of character change. It is equivalent to drawing states at random from a hat. Consider a set of tip_states and an evolutionary model with transition matrix Q. If likeihood(Q) given tip_states is similar to likelihood(total_garbage) given tip_states, then tip_states contains little historical information from which to infer state changes. However if likeihood(Q) given tip_states is greater than likelihood(total_garbage) given tip_states, tip_states does contain some information about historical character changes.
#' @return A numeric value equal to the likelihood of the 'total_garbage' model given tip_states.
#' @references Harmon, L., 2019. Phylogenetic comparative methods: learning from trees. https://lukejharmon.github.io/pcm/
#' @examples
#' ## simulate some data with slow evolutionary rates
#' tree <- rtree(50)
#' Q <- matrix(c(-0.2, 0.2, 0.2, -0.2), nrow = 2, ncol = 2)
#' true_history <- sim.history(tree, Q)
#' ## Estimate Q.
#' fitMK <- fitMk(tree, x = true_history$states, model = "ER")
#' ## Compare likelihoods.
#' fitMK$logLik
#' total_garbage(true_history$states)
#' fitMK$logLik > total_garbage(true_history$states)
#' ## simulate some data with very fast evolutionary rates
#' tree <- rtree(50)
#' Q <- matrix(c(-100, 100, 100, -100), nrow = 2, ncol = 2)
#' true_history <- sim.history(tree, Q)
#' ## Estimate Q.
#' fitMK <- fitMk(tree, x = true_history$states, model = "ER")
#' ## Compare likelihoods.
#' fitMK$logLik
#' total_garbage(true_history$states)
#' fitMK$logLik > total_garbage(true_history$states)
#' @export

total_garbage <- function(tip_states) {
    n <- length(tip_states)
    state_count <- table(tip_states)
    res <- numeric()
    for (i in 1:length(state_count)) {
        res <- c(res, as.numeric(state_count[[i]] %*% log(state_count[[i]] / n)))
    }
    return(sum(res))
}


#' Calculate AIC, AICc and BIC
#'
#' Function to calculate the AIC, AICc and BIC of a model.
#' @param loglik numeric. The log likelihood of the model.
#' @param k numeric. The number of free parameters of the model.
#' @param n numeric. The sample size (i.e. the number of observations).
#' @return A numeric vector comprising the AIC, AICc and BIC.
#' @references Akaike, H., 1998. Information theory and an extension of the maximum likelihood principle. In Selected papers of hirotugu akaike (pp. 199-213). New York, NY: Springer New York. \cr
#' Sugiura, N., 1978. Further analysis of the data by akaike's information criterion and the finite corrections: Further analysis of the data by akaike's. Communications in Statistics-theory and Methods, 7(1), pp.13-26. \cr
#' Hurvich, C.M. and Tsai, C.L., 1991. Bias of the corrected AIC criterion for underfitted regression and time series models. Biometrika, 78(3), pp.499-509.  \cr
#' Schwarz, G., 1978. Estimating the dimension of a model. The annals of statistics, pp.461-464.
#' @examples
#' ## simulate some binary data with the ARD model.
#' tree <- rtree(50)
#' Q <- structure(c(-0.2, 0.8, 0.2, -0.8), dim = c(2L, 2L))
#' true_history <- sim.history(tree, Q)
#' ## Estimate Q using ER and ARD models.
#' fitER <- fitMk(tree, x = true_history$states, model = "ER")
#' fitARD <- fitMk(tree, x = true_history$states, model = "ARD")
#' ## Calculate information criteria.
#' get_info(fitER$logLik, 1, 50)
#' get_info(fitARD$logLik, 2, 50)
#' @export

get_info <- function(loglik, k, n) {
    AIC <- 2 * k - 2 * loglik
    AICc <- AIC + (2 * k^2 + 2 * k) / (n - k - 1)
    BIC <- k * log(n) - 2 * loglik
    x <- c("AIC" = AIC, "AICc" = AICc, "BIC" = BIC)
    return(x)
}


#' Compare models using model weights
#'
#' Function to compare models based on AIC, AICc or BIC weights.
#' @param loglik numeric. A numeric vector comprising log likelihoods of competing model.
#' @param k a numeric vector comprising the number of parameters of competing model.
#' @param n a numeric vector comprising the number of samples of competing model.
#' @param method either "AIC", "AICc" or "BIC".
#' @param m.names an optional character vector of model names.
#' @return A data.frame comprising the log likelihood, number of parameters, number of samples, information criterion and model weight of each model.
#' @references Akaike, H., 1998. Information theory and an extension of the maximum likelihood principle. In Selected papers of hirotugu akaike (pp. 199-213). New York, NY: Springer New York. \cr
#' Sugiura, N., 1978. Further analysis of the data by akaike's information criterion and the finite corrections: Further analysis of the data by akaike's. Communications in Statistics-theory and Methods, 7(1), pp.13-26. \cr
#' Hurvich, C.M. and Tsai, C.L., 1991. Bias of the corrected AIC criterion for underfitted regression and time series models. Biometrika, 78(3), pp.499-509.  \cr
#' Schwarz, G., 1978. Estimating the dimension of a model. The annals of statistics, pp.461-464.
#' @examples
#' ## simulate some binary data with the ARD model.
#' tree <- rtree(50)
#' Q <- structure(c(-0.2, 0.8, 0.2, -0.8), dim = c(2L, 2L))
#' true_history <- sim.history(tree, Q)
#' ## Estimate Q using ER and ARD models.
#' fitER <- fitMk(tree, x = true_history$states, model = "ER")
#' fitARD <- fitMk(tree, x = true_history$states, model = "ARD")
#' ## Calculate model weights.
#' logL <- c(fitER$logLik, fitARD$logLik)
#' m.wts <- comp_models(loglik = logL, k = c(1, 2), n = 50, method = "BIC", m.names = c("ER", "ARD"))
#' m.wts
#'
#' @export

comp_models <- function(loglik, k, n, method = "AIC", m.names = NULL) {
    x <- which(c("AIC", "AICc", "BIC") == method)
    l <- length(loglik)
    if (is.null(m.names)) {
        m.names <- 1:l
    }
    info <- get_info(loglik, k, n)[(l * x - (l - 1)):(l * x)]
    weight <- exp(-0.5 * (info - min(info))) / sum(exp(-0.5 * (info - min(info))))
    results <- data.frame("model" = m.names, "loglik" = loglik, "k" = k, "n" = n, "info" = info, "info_wt" = weight)
    colnames(results)[5:6] <- c(method, paste(method, "_wt", sep = ""))
    rownames(results) <- NULL
    return(results)
}


#' Simulate a tree under Gause's law
#'
#' Function to simulate a tree under the assumption of competitive exclusion (Gause's law).
#' @param b a numeric value between 0 and 1. The probability of speciation per extant lineage per generation.
#' @param n numeric. The desired number of species to simulate.
#' @param t numeric. The desired number of generations to simulate.
#' @param ext logical. If T, simulate a mass extinction event.
#' @param ext_t numeric. The desired generation in which to simulate a mass extinction.
#' @param ext_t numeric. The desired generation in which to simulate a mass extinction.
#' @param ext_s numeric. The severity of the mass extinction between 0 and 1.
#' @return An object of class 'phylo'.
#' @details This function simulates an evolutionary process in discrete time under the assumption of competitive exclusion (Gause's law). The progenitor species starts with an integer value = 0, which represents the species' niche. Each generation, a species can speciate (produce a daughter species). Speciation is assumed to be budding. Daughter species inherit the parents trait +/- 1. This assumes daughter species occupy a niche close to it's parent. Each generation, the order in which species attempt to speciate is randomised. If a species attempts to speciate, yet the daughter lineage would occupy an already occupied niche, speciation does not occur. If the niche of a species becomes occupied before the species can attempt to speciate, that species instead becomes exitinct. Users can optionally specify a mass extinction using the ext logical argument. The mass extinction will occur at the generation specied by the user using the ext_t argument. The number of lineages that become extinct at the mass extinction interval is equal to the number of currently extant species * the mass extinction severity (ext_s), rounded to the nearest integer. Lineages that become extinct are determined randomly. The sim_g_tree() function effectively simulates a process whereby the extinction rate at any given time is proportional to the number of extant species at that time. Becuase of this, it produces tree topologies quite unlike those of birth-death trees. Trees produced by sim_g_tree() tend to be more asymmetrical (unbalanced) and have a higher proportion of extinct lineages. Diversification occurs linearly, rather than exponentially.
#' @examples
#' ## Simulate a tree of approx. 200 taxa
#' t1 <- sim_g_tree(b = 0.2, n = 200, t = 100000, ext = F)
#' plot(ladderize(t1), show.tip.label = F, direction = "upwards", no.margin = T)
#' ## Simulate a tree of 200 generations, with no extinction.
#' set.seed(1)
#' t2 <- sim_g_tree(b = 0.2, n = 10000, t = 200, ext = F)
#' plot(ladderize(t2), show.tip.label = F, direction = "upwards", no.margin = T)
#' ## Simulate a tree of 200 generations, with a mass extinction at gen 100.
#' set.seed(1)
#' t3 <- sim_g_tree(b = 0.2, n = 10000, t = 200, ext = T, ext_t = 100, ext_s = 0.9)
#' plot(ladderize(t3), show.tip.label = F, direction = "upwards", no.margin = T)
#'
#' @export

sim_g_tree <- function(b, n = 100, t = 1000, ext = F, ext_t = NULL, ext_s = NULL) {
    if (b <= 0 | b > 1) {
        stop("Birth rate (b) must be between 0 and 1")
    }
    if (ext == T) {
        if (ext_s <= 0 | b > 1) {
            stop("Mass extinction severity (ext_s) must be between 0 and 1")
        }
    }
    # numeric vector to store trait info for taxa that were alive in the previous gen.
    trait_old <- c("t1" = 0)
    # character vector to store all species (living + extinct)
    species <- "t1"
    tree <- "t1x"
    # data frame to store birth and death info.
    bd_df <- data.frame(taxon = "t1", birth = 0, death = NA)
    # start evolution
    gen <- 0
    repeat{
        gen <- gen + 1
        # numeric vector to store trait info for taxa that are alive in the current gen.
        trait_new <- numeric()
        # Check gen == ext_t. If so, simulate a mass extinction of severity = ext_s.
        if (ext == T) {
            if (gen == ext_t) {
                victims <- sample(names(trait_old), round(length(trait_old) * ext_s))
                trait_old <- trait_old[-which(names(trait_old) %in% victims)]
                for (i in victims) {
                    tree <- gsub(paste(i, "x", sep = ""), paste(i, ":", gen - bd_df[which(bd_df$taxon == i), 2], sep = ""), tree)
                    bd_df[which(bd_df$taxon == i), 3] <- gen
                }
            }
        }
        # check if everything is extinct, if so break
        if (length(trait_old) == 0) {
            break
        }
        # loop through each taxon that is alive.
        # note - bodge with as.character is so you can sample a vector of varying lengths including 1.
        alive <- as.character(which(is.na(bd_df$death)))
        for (i in bd_df[as.numeric(sample(alive)), 1]) {
            trait_x <- trait_old[[i]]
            names(trait_x) <- i
            # determine if species i goes extinct.
            if (trait_x %in% trait_new == F) {
                trait_new <- c(trait_new, trait_x)
                # determine if each alive taxon speciates (produces a daughter lineage).
                if (runif(1) <= b) {
                    # new taxa inherits parents trait + or - 1
                    trait_y <- trait_x + sample(c(-1, 1), 1)
                    if (trait_y %in% trait_new == F) {
                        n_tax <- paste("t", (length(species) + 1), sep = "")
                        species <- c(species, n_tax)
                        names(trait_y) <- n_tax
                        trait_new <- c(trait_new, trait_y)
                        anc_blen <- gen - bd_df[which(bd_df$taxon == i), 2]
                        bd_df[which(bd_df$taxon == i), 2] <- gen
                        bd_df <- rbind(bd_df, data.frame(taxon = n_tax, birth = gen, death = NA))
                        tree <- gsub(paste(i, "x", sep = ""), paste("(", i, "x, ", n_tax, "x):", anc_blen, sep = ""), tree)
                    }
                }
            } else {
                tree <- gsub(paste(i, "x", sep = ""), paste(i, ":", gen - bd_df[which(bd_df$taxon == i), 2], sep = ""), tree)
                bd_df[which(bd_df$taxon == i), 3] <- gen
            }
        }
        trait_old <- trait_new
        # break if species limit is reached or surpassed
        if (length(species) >= n) {
            break
        }
        # break if gen == t
        if (gen == t) {
            break
        }
    }
    bd_df[which(is.na(bd_df[, 3])), 3] <- gen
    for (i in names(trait_old)) {
        x <- which(bd_df$taxon == i)
        tree <- gsub(paste(i, "x", sep = ""), paste(i, ":", bd_df[x, 3] - bd_df[x, 2], sep = ""), tree)
    }
    t1 <- read.tree(text = paste(tree, ";", sep = ""))
    t1$root.time <- gen
    return(t1)
}


#' Calculate tree to tree distances in parallel
#'
#' Function to calculate tree to tree distances in parallel using the foreach package.
#' @param trees an object of class 'multiPhylo'.
#' @param method character specifying the distance metric. Can be "RF", "quartet", "CID", "MSID" or "SPR".
#' @param slices numeric. Number of sub matrices to compute
#' @param normalise logical. If T, distance metric is normalised.
#' @return A square matrix of tree to tree distances.
#' @details This function uses the foreach package to calculate tree to tree distances in parallel. Foreach allows for parallel computation of matrices, however tree to tree distance matrices are symmetrical, thus simply using foreach to calculate each cell of the matrix would result in 50 percent redundancy. To lower the amount of redundancy, the function splits the square matrix into a user specifed number of rectangular matrices (using the argument 'slices'). These are dealt with in serial, but each value of the rectangular matrices is computed in parallel. For example, if length(trees) == 99, and slices == 3, the function will split the calculation into three submatrices x[1:33, 1:99], x[34:66, 34:99] and x[67:99, 67:99]. This lowers the redundancy from 50 percent to less than 25 percent. In theory, tree distance matrices can be computed without any redundancy, for example using the future.apply package. However, in practice, I have found this to be nowhere near as fast. Whether or not the dist_m() function is faster than computing the distances in serial depends on a number of factors including the number of trees, the number of tips, the complexity of the distance metric and the number of availible cores. In general, this function is recommended for computing distances between > 1000 trees. The ideal number of slices is difficult to determine. A greater number of slices decreases redundancy but increases the number of serial operations. In general, I recommend setting slices to 3.
#' @examples
#' ## simulate two groups of trees
#' t1 <- rtree(40)
#' trees1 <- t1
#' for (i in 1:199) {
#'     trees1 <- c(trees1, rSPR(t1, 1))
#' }
#' t2 <- rSPR(t1, 3)
#' t2 <- multi2di(t2)
#' trees2 <- t2
#' for (i in 1:199) {
#'     trees2 <- c(trees2, rSPR(t2, 1))
#' }
#' trees <- c(trees1, trees2)
#'
#' ## Register parallel backend for Windows with doParallel
#' cl <- parallel::makeCluster(2)
#' doParallel::registerDoParallel(cl)
#'
#' ## Register parallel backend for Linux or MacOS with doParallel
#' nc <- parallel::detectCores()
#' doParallel::registerDoParallel(cores = nc)
#'
#' ## Calculate tree distances
#' tree_dists <- dist_m(trees, method = "RF", slices = 3, normalise = T)
#' ## Conduct PCA analysis on tree distances
#' pca_res <- prcomp(tree_dists)
#' ## Check proportion of variances of principal components
#' sum_res <- summary(pca_res)
#' # install.packages("ggplot2")
#' # install.packages("factoextra")
#' # library("ggplot2")
#' # library("factoextra")
#' fviz_eig(pca_res, addlabels = TRUE, hjust = -0.3)
#' ## plot PCA results
#' ggplot(pca_res$x, aes(PC1, PC2)) +
#'     geom_point(alpha = 0.4, size = 2) +
#'     xlab(paste("PC1 = ", sum_res$importance[2, 1], sep = "")) +
#'     ylab(paste("PC2 = ", sum_res$importance[2, 2], sep = "")) +
#'     theme_minimal()
#'
#' @export

dist_m <- function(trees, method, slices = 3, normalise = F) {
    if (normalise == T & method == "SPR") {
        warning("SPR distance cannot be normalised.")
    }
    col_length <- as.numeric(table(cut(rep(1:length(trees)), slices)))
    tree_sets <- list()
    trees2 <- trees
    for (i in 1:slices) {
        tree_sets[[i]] <- head(trees2, col_length[[i]])
        tree_sets[[i]] <- head(trees2, col_length[[i]])
        trees2 <- tail(trees2, (length(trees2) - col_length[[i]]))
    }
    trees2 <- tail(trees, (length(trees) - 1))
    dist_list <- list()
    for (j in 1:slices) {
        dist_list[[j]] <- foreach(x = iter(tree_sets[[j]]), .combine = "cbind") %dopar% {
            x1 <- vapply(iter(trees2), function(y) {
                if (method == "RF") {
                    return(RF.dist(x, y, normalize = normalise))
                } else if (method == "quartet") {
                    Qstat <- Quartet::QuartetStatus(x, y)
                    Qdist <- 2 * Qstat[[4]]
                    if (normalise == T) {
                        Qdist <- Qdist / Qstat[[1]]
                    }
                    return(Qdist)
                } else if (method == "CID") {
                    return(TreeDist::ClusteringInfoDist(x, y, normalize = normalise))
                } else if (method == "MSID") {
                    return(TreeDist::MatchingSplitInfoDistance(x, y, normalize = normalise))
                } else if (method == "SPR") {
                    return(SPR.dist(x, y))
                }
            }, numeric(1))
        }
        if (j < slices) {
            trees2 <- tail(trees2, length(trees2) - col_length[[j]])
        }
    }
    for (k in 1:slices) {
        dist_list[[k]] <- rbind(matrix(0, (length(trees) - nrow(dist_list[[k]])), ncol(dist_list[[k]])), dist_list[[k]])
    }
    dist_matrix <- dist_list[[1]]
    for (l in 2:slices) {
        dist_matrix <- cbind(dist_matrix, dist_list[[l]])
    }

    mdim <- nrow(dist_matrix)
    dist_matrix <- foreach(m = 1:mdim, .combine = "rbind") %dopar% {
        x <- as.numeric(dist_matrix[m, ])
        x[c(m:mdim)] <- 0
        x
    }
    colnames(dist_matrix) <- NULL
    dist_matrix <- dist_matrix + t(dist_matrix)
    colnames(dist_matrix) <- NULL
    return(dist_matrix)
}


#' Summarise a nexdat object
#'
#' Summarise taxon occupancy, missing data and gap proportions for a
#' phylogenetic character matrix.
#'
#' @param x An object of class \code{"nexdat"}.
#'
#' @return An object of class \code{"summary_nexdat"} containing summary
#' statistics for the dataset and per-taxon missing data information.
#'
#' @details
#' This function calculates:
#' \itemize{
#'   \item the number of taxa
#'   \item the number of characters
#'   \item the proportion of missing characters per taxon
#'   \item the proportion of gaps per taxon
#' }
#'
#' Missing characters are defined as:
#' \code{"?"}, \code{"n"} and \code{"x"}.
#'
#' Gap characters are defined as:
#' \code{"-"}.
#'
#' @examples
#' data(Lavoue2016)
#'
#' summary(Lavoue2016$dna)
#'
#' @export

summary.nexdat <- function(x, ...) {
    if (!inherits(x, "nexdat")) {
        warning("Object is not class 'nexdat'")
    }

    x <- lapply(x, tolower)

    ntax <- length(x)
    nchar <- length(x[[1]])

    taxa <- names(x)

    # ------------------------------------------------------------
    # calculate missing data
    # ------------------------------------------------------------

    prop_missing <- vapply(
        x,
        function(z) {
            round(
                sum(z %in% c("?", "n", "x")) / length(z),
                4
            )
        },
        numeric(1)
    )

    # ------------------------------------------------------------
    # calculate gaps
    # ------------------------------------------------------------

    prop_gaps <- vapply(
        x,
        function(z) {
            round(
                sum(z == "-") / length(z),
                4
            )
        },
        numeric(1)
    )

    # ------------------------------------------------------------
    # overall summary
    # ------------------------------------------------------------

    overall <- data.frame(
        Ntax = ntax,
        Nchar = nchar
    )

    # ------------------------------------------------------------
    # per-taxon summary
    # ------------------------------------------------------------

    total <- data.frame(
        taxon = taxa,
        missing = prop_missing,
        gaps = prop_gaps,
        row.names = taxa,
        stringsAsFactors = FALSE
    )

    total$taxon <- NULL

    # ------------------------------------------------------------
    # output
    # ------------------------------------------------------------

    res <- list(
        data = overall,
        total = total
    )

    class(res) <- "summary_nexdat"

    return(res)
}


#' Summarise a multi-partition phylogenetic dataset
#'
#' Summarise taxon occupancy, missing data and partition statistics for a
#' \code{"multi_nexdat"} object.
#'
#' @param object An object of class \code{"multi_nexdat"}.
#'
#' @param ... Additional arguments (currently unused).
#'
#' @return An object of class \code{"summary_nexdat"} containing:
#' \itemize{
#'   \item \code{data}: overall dataset statistics
#'   \item \code{partitions}: per-partition summary statistics
#'   \item \code{taxon_missing}: a taxon-by-partition matrix of
#'   missing data proportions
#' }
#'
#' @details
#' This function summarises partitioned phylogenetic datasets and
#' calculates:
#' \itemize{
#'   \item the total number of taxa
#'   \item the total number of characters
#'   \item the number of partitions
#'   \item partition-specific character counts
#'   \item partition-specific missing data proportions
#'   \item partition-specific gap proportions
#'   \item taxon occupancy across partitions
#' }
#'
#' Missing characters are defined as:
#' \code{"?"}, \code{"n"} and \code{"x"}.
#'
#' Gap characters are defined as:
#' \code{"-"}.
#'
#' Taxa absent from a partition are treated as completely missing for
#' that partition.
#'
#' Partition metadata are recovered from the
#' \code{"part.info"} attribute where available.
#'
#' The \code{taxon_missing} component contains the proportion of missing
#' characters for each taxon in each partition and can be used for
#' occupancy filtering, quality control and visualisation of phylogenomic
#' completeness.
#'
#' @examples
#' data(Lavoue2016)
#'
#' ## Create partitioned dataset
#' x <- cat_data(
#'     Lavoue2016$standard,
#'     Lavoue2016$dna,
#'     use.part.info = TRUE
#' )
#'
#' ## Summarise dataset
#' s <- summary(x)
#'
#' ## Overall statistics
#' s$data
#'
#' ## Partition statistics
#' s$partitions
#'
#' ## Taxon occupancy matrix
#' s$taxon_missing
#'
#' @export

summary.multi_nexdat <- function(object, ...) {
    x <- object

    if (!inherits(x, "multi_nexdat")) {
        stop("Object is not class 'multi_nexdat'")
    }

    part_names <- names(x)

    if (is.null(part_names)) {
        part_names <- paste0("partition_", seq_along(x))
    }

    # ------------------------------------------------------------
    # recover partition metadata
    # ------------------------------------------------------------

    part_info <- attr(x, "part.info")

    if (is.null(part_info)) {
        part_info <- data.frame(
            partition = part_names,
            type = NA_character_,
            stringsAsFactors = FALSE
        )
    }

    taxa <- sort(unique(unlist(lapply(x, names))))

    # ------------------------------------------------------------
    # overall summary
    # ------------------------------------------------------------

    total_taxa <- length(taxa)

    total_chars <- sum(
        vapply(
            x,
            function(z) length(z[[1]]),
            numeric(1)
        )
    )

    overall <- data.frame(
        Ntax = total_taxa,
        Nchar = total_chars,
        Npart = length(x)
    )

    # ------------------------------------------------------------
    # partition summary
    # ------------------------------------------------------------

    partition_summary <- data.frame(
        partition = character(),
        type = character(),
        Ntax = integer(),
        Nchar = integer(),
        missing = numeric(),
        gaps = numeric(),
        stringsAsFactors = FALSE
    )

    # ------------------------------------------------------------
    # taxon x partition missingness matrix
    # ------------------------------------------------------------

    taxon_missing <- data.frame(
        taxon = taxa,
        stringsAsFactors = FALSE
    )

    rownames(taxon_missing) <- taxa

    # ------------------------------------------------------------
    # summarise each partition
    # ------------------------------------------------------------

    for (i in seq_along(x)) {
        part <- lapply(x[[i]], tolower)

        vec <- unlist(part)

        ntax <- length(part)
        nchar <- length(part[[1]])

        total_cells <- length(vec)

        missing_prop <- round(
            sum(vec %in% c("?", "n", "x")) / total_cells,
            4
        )

        gap_prop <- round(
            sum(vec == "-") / total_cells,
            4
        )

        datatype <- part_info$type[
            match(part_names[i], part_info$partition)
        ]

        partition_summary <- rbind(
            partition_summary,
            data.frame(
                partition = part_names[i],
                type = datatype,
                Ntax = ntax,
                Nchar = nchar,
                missing = missing_prop,
                gaps = gap_prop,
                stringsAsFactors = FALSE
            )
        )

        # --------------------------------------------------------
        # per-taxon missing data
        # --------------------------------------------------------

        missing_vec <- numeric(length(taxa))

        for (j in seq_along(taxa)) {
            tx <- taxa[j]

            if (is.null(part[[tx]])) {
                # completely missing taxon
                missing_vec[j] <- 1
            } else {
                seqx <- part[[tx]]

                missing_vec[j] <- round(
                    sum(seqx %in% c("?", "n", "x")) /
                        length(seqx),
                    4
                )
            }
        }

        taxon_missing[[part_names[i]]] <- missing_vec
    }

    rownames(partition_summary) <- NULL

    # remove redundant taxon column
    taxon_missing$taxon <- NULL

    # ------------------------------------------------------------
    # output
    # ------------------------------------------------------------

    res <- list(
        data = overall,
        partitions = partition_summary,
        taxon_missing = taxon_missing
    )

    class(res) <- "summary_nexdat"

    return(res)
}


#' Brier Score
#'
#' Function to calculate the Brier score given a vector of predicted probabilities and a vector of actual outcomes.
#' @param prediction a numeric vector of length equal to the number of possible outcomes. Each element represents the probability (between 0 and 1) of a possible outcome.
#' @param truth A vector of actual outcomes, with 0 indicating the outcome did not occur and 1 indicating it did.
#' @return A Brier score between 0 and 1.
#' @details to do!
#' @examples
#' ## Example marginal ancestral state estimate for a node
#' x <- runif(n = 4, min = 0, max = 10)
#' x <- x / sum(x)
#' names(x) <- 1:4
#' x
#' ## Example true data
#' y <- sample(c(1, 0, 0, 0))
#' names(y) <- 1:4
#' y
#' ## Calculate Brier score
#' Brier(prediction = x, truth = y)
#'
#' @export

Brier <- function(prediction, truth) {
    n <- length(truth)
    if (n != length(prediction)) {
        stop("truth and prediction are different lengths!")
    }
    if (max(prediction) > 1) {
        stop("You cannot have a probability greater than 1")
    }
    squared_diff <- (prediction - truth)^2
    b_score <- (sum(squared_diff)) / n
    return(b_score)
}


#' Multicalss Brier Score
#'
#' Function to calculate the Multiclass Brier score given a matrix of predicted probabilities and a vector or matrix of actual outcomes.
#' @param prediction a matrix of predicted probabilities.
#' @param truth a numeric vector of length equal to the number of classes with each element encoding the true outcome. Alternatively, a one-hot encoded matrix with rows equal to the number of classes and columns equal to the number of outcomes.
#' @return The multiclass Brier score.
#' @details to do!
#' @examples
#' ## Simulate some tip data
#' t1 <- rtree(20)
#' Q <- structure(c(-0.5, 0.4, 0.05, 0.3, -0.5, 0.5, 0.2, 0.1, -0.55), dim = c(3L, 3L), dimnames = list(c("1", "2", "3"), c("1", "2", "3")))
#' sim_x <- sim.Mk(t1, Q, internal = T)
#' tip_states <- head(sim_x, Ntip(t1))
#' node_states <- tail(sim_x, Nnode(t1))
#' ## Estimate ancestral states
#' fitARD <- fitMk(t1, x = tip_states, model = "ARD")
#' ancARD <- ancr(fitARD)
#' ## Calculate Multiclass Brier score
#' multBrier(prediction = ancARD$ace, truth = node_states)
#'
#' @export
multBrier <- function(prediction, truth) {
    if (!is.matrix(prediction)) {
        stop("prediction must be a matrix of class probabilities!")
    }

    if (is.matrix(truth)) {
        one_hot <- truth
    } else if (is.atomic(truth)) {
        one_hot <- matrix(
            0,
            nrow = length(truth),
            ncol = ncol(prediction)
        )

        one_hot[cbind(seq_along(truth), truth)] <- 1
    } else {
        stop("truth must be either a vector or a matrix!")
    }

    if (!identical(dim(prediction), dim(one_hot))) {
        stop("prediction and truth have different dimensions!")
    }

    mean(rowSums((prediction - one_hot)^2))
}

#' Raw error
#'
#' Function to calculate the Raw error given a vector of predicted probabilities and a vector of actual outcomes.
#' @param prediction a numeric vector of length equal to the number of possible outcomes. Each element represents the probability (between 0 and 1) of a possible outcome.
#' @param truth A vector of actual outcomes, with 0 indicating the outcome did not occur and 1 indicating it did.
#' @return A Raw error between 0 and 1.
#' @details to do!
#' @examples
#' ## Example marginal ancestral state estimate for a node
#' x <- runif(n = 4, min = 0, max = 10)
#' x <- x / sum(x)
#' names(x) <- 1:4
#' x
#' ## Example true data
#' y <- sample(c(1, 0, 0, 0))
#' names(y) <- 1:4
#' y
#' ## Calculate Raw error
#' Raw(prediction = x, truth = y)
#'
#' @export

Raw <- function(prediction, truth) {
    n <- length(truth)
    if (n != length(prediction)) {
        stop("truth and prediction are different lengths!")
    }
    if (max(prediction) > 1) {
        stop("You cannot have a probability greater than 1")
    }
    r_score <- 1 - sum(prediction[which(truth == 1)])
    return(r_score)
}


#' Multiclass Raw error
#'
#' Function to calculate the Multiclass Raw error given a matrix of predicted probabilities and a vector or matrix of actual outcomes.
#' @param prediction a matrix of predicted probabilities.
#' @param truth a numeric vector of length equal to the number of classes with each element encoding the true outcome. Alternatively, a one-hot encoded matrix with rows equal to the number of classes and columns equal to the number of outcomes.
#' @return The multiclass Raw error.
#' @details to do!
#' @examples
#' ## Simulate some tip data
#' t1 <- rtree(20)
#' Q <- structure(c(-0.5, 0.4, 0.05, 0.3, -0.5, 0.5, 0.2, 0.1, -0.55), dim = c(3L, 3L), dimnames = list(c("1", "2", "3"), c("1", "2", "3")))
#' sim_x <- sim.Mk(t1, Q, internal = T)
#' tip_states <- head(sim_x, Ntip(t1))
#' node_states <- tail(sim_x, Nnode(t1))
#' ## Estimate ancestral states
#' fitARD <- fitMk(t1, x = tip_states, model = "ARD")
#' ancARD <- ancr(fitARD)
#' ## Calculate Multiclass Raw error
#' multRaw(prediction = ancARD$ace, truth = node_states)
#' @export

multRaw <- function(prediction, truth) {
    ## Convert truth to a one-hot matrix if necessary
    if (is.matrix(truth)) {
        one_hot <- truth
    } else if (is.atomic(truth)) {
        one_hot <- matrix(
            0,
            nrow = length(truth),
            ncol = ncol(prediction)
        )

        one_hot[cbind(seq_along(truth), truth)] <- 1
    } else {
        stop("truth must be either a matrix or an atomic vector!")
    }

    ## Check dimensions
    if (!identical(dim(prediction), dim(one_hot))) {
        stop(
            sprintf(
                "prediction (%d × %d) and truth (%d × %d) have different dimensions.",
                nrow(prediction), ncol(prediction),
                nrow(one_hot), ncol(one_hot)
            )
        )
    }

    ## Calculate the mean raw error
    mean(1 - rowSums(prediction * one_hot))
}

#' Shannon Entropy
#'
#' Function to calculate the Shannon Entropy of a vector or probabilities.
#' @param x a numeric vector of probabilities that sum to 1.
#' @return The Shannon Entropy score.
#' @details to do!
#' @examples
#' ## Load data
#' head(vert_data$morph)
## Convert secondary osteon character to tip priors, interpreting inapplicable ('-') as an additional state (i.e. absent).
#' tp <- get_tip_priors(vert_data$morph[, 2], extra_state = T)
#' colnames(tp[[1]]) <- c("bone absent", "secondary osteons absent", "secondary osteons present")
## Get ancestral state estimates
#' fitER <- fitMk(tree = vert_data, x = tp[[1]], model = "ER")
#' ancER <- ancr(fitER)
#' ## Calculate mean Entropy
#' mean(apply(ancER$ace, 1, entropy))
#' @export

entropy <- function(x) {
    # Ensure x is numeric
    if (is.numeric(x) == F) {
        stop("x is not numeric!")
    }
    # Ensure probabilities sum to 1
    if (round(sum(x), digits = 5) != 1) {
        stop("Probabilities do not sum to 1")
    }
    x <- x[x > 0]
    e_score <- -sum(x * log2(x))
    return(e_score)
}


#' Leave-One-Out Cross-Validation
#'
#' Function to conduct leave-one-out cross-validation on an ancestral state estimation model.
#' @param tree an object of class 'phylo'.
#' @param x a vector of tip values for species; names(x) should be the species names.
#' @param model a character string containing the model or a transition model specified in the form of a matrix. See ace for more details.
#' @param fixedQ fixed value of transition matrix Q, if one is desired.
#' @param tips Index of tips used for cross validation. By default this is set to include all tips of the tree.
#' @param type determines the reconstruction type. Either "joint" or "marginal".
#' @param drop.tip logical. If TRUE, tip is dropped during model fitting.
#' @param parallel logical. If TRUE, foreach is used to conduct the cross-validation in parallel. If FALSE, foreach is used to conduct the cross-validation in serial.
#' @param ... optional arguments, including pi, the prior distribution at the root node (defaults to pi="equal"). Other options for pi include pi="fitzjohn" (which implements the prior distribution of FitzJohn et al. 2009), pi="estimated" (which finds the stationary distribution of state frequencies and sets that as the prior), or an arbitrary prior distribution specified by the user.
#' @return A numeric vector reporting the mean Raw error, the Brier score and the mean log likelihood of the model.
#' @details This function performs leave-one-out cross-validation using phytools::fitMk() and phytools::ancr(). By default, it iterates over each tip in the phylogenetic tree. In each iteration, the model is fitted after pruning the selected tip from the tree. The tip is then reintroduced with its state set as uncertain, and ancestral states — including the uncertain tip — are re-estimated using phytools::ancr() with the tips = TRUE option. The predicted state for the uncertain tip is compared to its true state, and the Raw error, Brier score, and log-likelihood are recorded. After completing all iterations, the function returns the mean Raw error, mean Brier score, and mean log-likelihood across all tips. Optionally, cross-validation can be restricted to a subset of tips by specifying the tips argument. If drop.tip is set to FALSE, the model is instead fitted to the full tree with the tip's state made uncertain, without pruning the tip from the tree. This approach is slightly faster but less statistically robust, as it can potentially introduce data leakage.
#' @examples
#' ## Load data
#' head(vert_data$morph)
## Convert secondary osteon character to tip priors, interpreting inapplicable ('-') as an additional state (i.e. absent).
#' tp <- get_tip_priors(vert_data$morph[, 2], extra_state = T)
#' colnames(tp[[1]]) <- c("bone absent", "secondary osteons absent", "secondary osteons present")
#' ## Register parallel backend for Windows with doParallel
#' cl <- parallel::makeCluster(2)
#' doParallel::registerDoParallel(cl)
#' ## Register parallel backend for Linux or MacOS with doParallel
#' nc <- parallel::detectCores()
#' doParallel::registerDoParallel(cores = nc)
## Compare mean error of ER and ARD models using loo_cv.
#' loo_cv(tree = vert_data, x = tp[[1]], model = "ER")
#' loo_cv(tree = vert_data, x = tp[[1]], model = "ARD")
#' stopCluster(cl)
#' @export

loo_cv <- function(tree, x, model = "ER", fixedQ = NULL,
                   tips = seq(Ntip(tree)),
                   type = "marginal",
                   drop.tip = TRUE,
                   parallel = TRUE,
                   ...) {
    if (!type %in% c("joint", "marginal")) {
        stop("type must be either 'joint' or 'marginal'!")
    }

    args.x <- list(...)

    if (!is.matrix(x)) {
        x <- to.matrix(x, sort(unique(x)))
    }

    x <- x[tree$tip.label, ]
    m <- ncol(x)

    `%op%` <- if (parallel) foreach::`%dopar%` else foreach::`%do%`

    res <- foreach::foreach(
        i = tips, .combine = "cbind",
        .packages = c("treesurgeon", "phytools")
    ) %op% {
        x2 <- x
        x2[i, ] <- 1
        true_state <- x[i, ]

        if (drop.tip) {
            tree_temp <- drop.tip(tree, tree$tip.label[i])
            x_temp <- x[-i, , drop = FALSE]

            object <- do.call(fitMk, c(
                list(
                    tree = tree_temp, x = x_temp,
                    model = model, fixedQ = fixedQ
                ),
                args.x
            ))

            object$data <- x2
            object$tree <- tree
        } else {
            object <- do.call(fitMk, c(
                list(
                    tree = tree, x = x2,
                    model = model, fixedQ = fixedQ
                ),
                args.x
            ))
        }

        cv <- ancr(object, tips = TRUE, type = type)

        if (!is.matrix(cv$ace)) {
            cv$ace <- to.matrix(cv$ace, seq_len(m))
        }

        c(
            Raw = treesurgeon::Raw(cv$ace[i, ], true_state),
            Brier = treesurgeon::Brier(cv$ace[i, ], true_state),
            `mean logL` = object$logLik
        )
    }

    rowMeans(res)
}


#' Comma-seperated values to phyDat
#'
#' Function to convert a taxon-by-character matrix of categorical data in csv format into a phyDat object.
#' @param file the name of the file which the data are to be read from.
#' @param ... Further arguments to be passed to read.csv().
#' @return An object of class phyDat.
#' @details This function is a conveniant shortcut for importing a taxon-by-character matrix of categorical data saved as a csv file and converting it directly into phyDat objects. Categorical tokens (e.g. 0, 1, 2... -, ?) are interpreted using the treesurgeon function get_contrast().
#' @examples
#' ## Load data
#' data(KeatingDonoghue)
#' ## write as csv file
#' write.csv(KeatingDonoghue, file = "temp.csv")
#' ## Import using the function
#' phy_dat <- csv_to_phyDat(file = "temp.csv", row.names = 1)
#' phy_dat
#' ## delete temporary csv
#' file.remove("temp.csv")
#'
#' @export
#'
csv_to_phyDat <- function(file, ...) {
    dat <- read.csv(file, ...)
    dat2 <- as.matrix(dat)
    cont <- get_contrast(dat2)
    pdat <- phyDat(dat2, type = "USER", contrast = cont)
    return(pdat)
}


#' Quick Parsimony
#'
#' Function to conduct a quick and dirty parsimony search. Perfect for teaching.
#' @param data 	An object of class phyDat containing characters.
#' @param outgroup 	string that matches the taxon to root the tree on.
#' @param plot 	logical. If true, plots the most parsimonious tree.
#' @param ... Further arguments to be passed to pratchet().
#' @return An object of class phylo.
#' @details This function is designed for a quick and dirty parsimony search. It will use the default parameters of the phangorn function pratchet() for conducting a tree search. Users are advised to read the help page for phangorn::pratchet if they wish to conduct a more exhaustive parsimony search. Other alternatives are availible (e.g. TreeSearch).
#' @examples
#' ## Load data
#' data(KeatingDonoghue)
#' ## convert to phyDat
#' cont <- get_contrast(KeatingDonoghue)
#' pdat <- phyDat(KeatingDonoghue, type = "USER", contrast = cont)
#' ## Run a quick parsimony search
#' tree <- quick_pars(pdat, plot = T, outgroup = "Cephalochordata")
#'
#' @export
#'
quick_pars <- function(data, outgroup = 1, plot = T, ...) {
    dm <- dist.hamming(data)
    tree <- NJ(dm)
    treeSPR <- optim.parsimony(tree, data)
    treeRatchet <- pratchet(data, start = treeSPR, ...)
    if (class(treeRatchet) == "multiPhylo") {
        treeRatchet <- lapply(treeRatchet, function(x) {
            tree_x <- ladderize(x)
            tree_x <- root(tree_x, outgroup = outgroup)
            tree_x
        })
        class(treeRatchet) <- "multiPhylo"
    } else {
        treeRatchet <- ladderize(treeRatchet)
        treeRatchet <- root(treeRatchet, outgroup = outgroup)
    }
    if (plot == T) {
        plot(treeRatchet, cex = 0.5, no.margin = T)
    }
    return(treeRatchet)
}

#' Add Zero Edges
#'
#' Function to add zero length edges to nodes of a phylo object.
#' @param tree 	an object of class 'phylo'.
#' @param node 	integer object specifying nodes to add zero-length edges to, where 1 = root.
#' @return An object of class phylo.
#' @details This function adds zero-length edges to a user-specified set of internal nodes of a phylo object (defualt = all internal nodes). This is useful if you need to constrain internal nodes to a particular state during ancestral state estimation.
#' @examples
#' t1 <- rtree(10)
#' par(mfrow = c(2, 1))
#' plot(t1, no.margin = T)
#' t2 <- add_zero_edges(t1)
#' plot(t2, no.margin = T)
#' par(mfrow = c(1, 1))
#'
#' @export

add_zero_edges <- function(tree, node = 1:Nnode(tree)) {
    for (i in node) {
        tree <- bind.tip(tree = tree, tip.label = paste("XXXXXX_", i, sep = ""), edge.length = 0, where = i + Ntip(tree), position = 0)
    }
    return(tree)
}

#' Get Descendant Edges
#'
#' Function that, for each edge in a phylo object, returns a vector of descendant edges.
#' @param tree 	an object of class 'phylo'.
#' @param current logical. If true, returns current edge in list of descendants.
#' @return a list of length = Nedge(tree) containing the edge indices of each edge descending from edge = i.
#' @details Internal function used in anc_timeslice().
#' @examples
#' t1 <- rtree(10)
#' get_descendant_edges(t1)
#'
#' @export

get_descendant_edges <- function(tree, current = TRUE) {
    edge_matrix <- tree$edge
    n <- nrow(edge_matrix)
    res <- vector("list", n)

    for (i in seq_len(n)) {
        child_node <- edge_matrix[i, 2]

        dec_nodes <- c(
            child_node,
            unlist(Descendants(
                node = child_node,
                x = tree,
                type = "all"
            ))
        )

        dec_edges <- which(edge_matrix[, 1] %in% dec_nodes)

        if (current) {
            dec_edges <- unique(c(dec_edges, i))
        }

        res[[i]] <- dec_edges
    }

    names(res) <- seq_len(n)
    return(res)
}

#' Anc timeslice
#'
#' Function that estimates ancestral trait values along each edge of a phylogenetic tree, based on a continuous trait and a user-specified number of time slices.
#' @param tree 	an object of class 'phylo'.
#' @param x vector of tip values for species; names(x) should be the species names.
#' @param anc vector of internal node values. If not specified, these will be estimated using BM.
#' @param slices integer specifying the number of timeslices to use.
#' @return Returns a list of length slices + 1, containing the trait value at the root and for each edge intersecting each timeslice.
#' @details Modified from phytools blog: see https://blog.phytools.org/2017/01/extracting-reconstructed-trait-values.html. If node values are suplied using the 'anc' argument, internal node values are fixed using add_zero_edges(). The function then uses phytools::fastAnc to interpolate between fixed node values.
#' @examples
#' t1 <- pbtree(n = 10)
#' ## Simulate trait
#' x <- fastBM(t1)
#' anc_timeslice(t1, x, slices = 10)
#' @export

anc_timeslice <- function(
  tree, x, slices = 10, model = c("BM", "BMT", "OU"),
  sigma2 = 1, mu = 0, alpha = 1, theta = 0, anc = NULL
) {
    model <- match.arg(model)

    if (!inherits(tree, "phylo")) {
        stop("tree must be of class 'phylo'")
    }

    if (is.null(tree$edge.length)) {
        stop("tree must have edge lengths")
    }

    if (!is.numeric(slices) || length(slices) != 1 ||
        is.na(slices) || !is.finite(slices) ||
        slices < 1 || slices != as.integer(slices)) {
        stop("slices must be a single positive integer")
    }

    if (is.null(names(x))) {
        names(x) <- tree$tip.label
        warning("x had no names; assuming order matches tree$tip.label")
    }

    if (!is.numeric(x)) {
        stop("x must be a numeric vector")
    }

    if (!all(tree$tip.label %in% names(x))) {
        stop("x must contain values for every tip in the tree")
    }

    x <- x[tree$tip.label]

    if (any(!is.finite(x))) {
        stop("x must contain only finite values")
    }

    Ntip <- length(tree$tip.label)
    Nnode <- tree$Nnode

    if (is.null(anc)) {
        if (model == "BM") {
            anc_states <- fastAnc(tree, x)
        } else if (model == "BMT") {
            times <- node.depth.edgelength(tree)
            x_centered <- x - mu * times[seq_len(Ntip)]
            anc_states <- fastAnc(tree, x_centered)
            anc_states <- anc_states + mu *
                times[(Ntip + 1):(Ntip + Nnode)]
        } else if (model == "OU") {
            anc_states <- anc.ML(
                tree, x,
                model = "OU",
                sig2 = sigma2,
                alpha = alpha,
                theta = theta
            )$ace
        }
    } else {
        if (!is.numeric(anc) || length(anc) != Nnode) {
            stop(
                "anc must be a numeric vector with length equal ",
                "to the number of internal nodes"
            )
        }

        if (any(!is.finite(anc))) {
            stop("anc must contain only finite values")
        }

        anc_states <- anc
    }

    node_values <- c(x, anc_states)
    names(node_values) <- c(
        seq_len(Ntip),
        (Ntip + 1):(Ntip + Nnode)
    )

    H <- nodeHeights(tree)
    Tmax <- max(H)
    tslice <- seq(0, Tmax, length.out = slices + 1)

    res <- vector("list", length(tslice[-1]))

    for (i in seq_along(tslice[-1])) {
        t <- tslice[-1][[i]]
        ii <- which(H[, 1] <= t & H[, 2] > t)

        frac <- (t - H[ii, 1]) / (H[ii, 2] - H[ii, 1])

        parent_nodes <- tree$edge[ii, 1]
        child_nodes <- tree$edge[ii, 2]

        slice_vals <- node_values[as.character(parent_nodes)] +
            frac * (
                node_values[as.character(child_nodes)] -
                    node_values[as.character(parent_nodes)]
            )

        names(slice_vals) <- ii
        res[[i]] <- slice_vals
    }

    root_node <- Ntip + 1
    root_slice <- node_values[as.character(root_node)]

    res <- c(list(root_slice), res)
    names(res) <- 0:(length(res) - 1)

    t100_tips <- which(
        round(node.depth.edgelength(tree), 8) == round(Tmax, 8)
    )

    t100_edges <- which(tree$edge[, 2] %in% t100_tips)

    res[[slices + 1]] <- x[t100_tips]
    names(res[[slices + 1]]) <- t100_edges

    return(res)
}

#' Species Sorting
#'
#' Decomposes changes in the mean value of a continuous trait through time
#' into contributions from anagenesis, extinction and speciation
#' (cladogenesis).
#'
#' @param tree An object of class \code{phylo}, with branch lengths
#'   representing time.
#' @param x A numeric vector of trait values for the terminal taxa.
#'   Names should correspond to the tip labels in \code{tree}. If
#'   unnamed, values are assumed to be in the same order as
#'   \code{tree$tip.label}.
#' @param anc Optional numeric vector of ancestral trait values for the
#'   internal nodes of the tree. Values must be supplied in the order
#'   of the internal node numbers. If \code{NULL}, ancestral states are
#'   estimated under a Brownian motion model using \code{fastAnc}.
#' @param slices Integer specifying the number of time intervals into
#'   which the tree is divided. Increasing this value increases temporal
#'   resolution and can improve the detection of short-lived lineages
#'   and evolutionary events.
#'
#' @return A list containing two elements:
#' \describe{
#'   \item{\code{timeslice}}{A data frame containing the decomposition
#'   for each time interval. Its columns are:
#'     \describe{
#'       \item{\code{time}}{Time since the root of the tree.}
#'       \item{\code{delta_x}}{Observed change in the mean trait value
#'       between successive time slices.}
#'       \item{\code{delta_xa}}{Contribution of anagenesis to the
#'       change in the mean trait value.}
#'       \item{\code{delta_xe}}{Contribution of extinction to the
#'       change in the mean trait value.}
#'       \item{\code{delta_xc}}{Contribution of speciation
#'       (cladogenesis) to the change in the mean trait value.}
#'       \item{\code{prop_xa}}{Proportion of the observed change
#'       attributed to anagenesis.}
#'       \item{\code{prop_xe}}{Proportion of the observed change
#'       attributed to extinction.}
#'       \item{\code{prop_xc}}{Proportion of the observed change
#'       attributed to speciation.}
#'       \item{\code{n_a}}{Number of continuing ancestral lineages
#'       between successive time slices.}
#'       \item{\code{n_omega}}{Number of additional descendant
#'       lineages produced by speciation.}
#'       \item{\code{n_mu}}{Number of lineages that become extinct
#'       between successive time slices.}
#'       \item{\code{xa}}{Cumulative contribution of anagenesis to
#'       the mean trait value.}
#'       \item{\code{xe}}{Cumulative contribution of extinction to
#'       the mean trait value.}
#'       \item{\code{xc}}{Cumulative contribution of speciation to
#'       the mean trait value.}
#'       \item{\code{xac}}{Combined cumulative contribution of
#'       anagenesis and speciation (\code{xa + xc}).}
#'       \item{\code{x}}{Observed mean trait value. Reconstructed as
#'       \code{xa + xe + xc}.}
#'       \item{\code{x_sd}}{Standard deviation of the trait values
#'       across lineages at that time slice.}
#'     }
#'   }
#'   \item{\code{mean components}}{A numeric vector containing the
#'   mean values of \code{prop_xa}, \code{prop_xe}, \code{prop_xc}
#'   and \code{prop_xac} across time intervals.}
#' }
#'
#' Proportions are returned as \code{NA} for intervals in which the
#' observed mean trait change is zero, because the relative
#' contributions are undefined. The initial time slice has no preceding
#' interval, so interval-specific changes, proportions and lineage
#' counts are also \code{NA}.
#'

#' @details
#' This method expands on the approach described by Quintero (2025). It
#' partitions changes in the mean trait value of a clade through time into
#' contributions from extinction, anagenesis and cladogenesis.
#'
#' The phylogenetic tree is divided into equally spaced time slices. Trait
#' values at the points where slices intersect branches are obtained by
#' linear interpolation between ancestral and descendant node values, using
#' [anc_timeslice()].
#'
#' For each interval between successive time slices (\eqn{t_0} and
#' \eqn{t_1}), lineages are classified according to their fate:
#' \itemize{
#'   \item \strong{Continuing lineages:} Ancestral lineages at \eqn{t_0}
#'   that have at least one descendant at \eqn{t_1}.
#'   \item \strong{Additional descendant lineages:} Descendant lineages at
#'   \eqn{t_1} in excess of one per continuing ancestral lineage. These
#'   represent the contribution of cladogenesis.
#'   \item \strong{Extinct lineages:} Ancestral lineages at \eqn{t_0} that
#'   have no descendants at \eqn{t_1}.
#' }
#'
#' Where a continuing ancestral lineage has multiple descendants, the mean
#' trait value of all its descendants at \eqn{t_1} is calculated and assigned
#' to each descendant lineage. For example, if an ancestral lineage has
#' three descendants, each is assigned the mean trait value of those three
#' descendants. One descendant represents the continuing ancestral lineage,
#' while the other two count as additional lineages.
#'
#' This assignment preserves the overall mean trait value at \eqn{t_1},
#' while separating the change in mean trait value along continuing lineages
#' from the effect of producing additional lineages. Differences in trait
#' values among descendants are therefore not attributed to anagenesis
#' within that interval. The cladogenetic component does not measure trait
#' divergence among daughter lineages, but rather the effect of lineage
#' production on the overall mean trait value.
#'
#' The assigned descendant-mean values are used only for the decomposition
#' of the current interval. The next interval starts from the actual
#' interpolated trait values at \eqn{t_1}, with the assignment recalculated
#' independently for that interval. Consequently, differences among
#' descendant lineages can contribute to the decomposition of subsequent
#' intervals.
#'
#' The observed change in the mean trait value is decomposed sequentially,
#' first accounting for extinction, then anagenesis, and finally
#' cladogenesis. This ordering determines how the change is attributed among
#' components; a different ordering would produce different individual
#' contributions, although their sum would remain the observed change.
#'
#' Let \eqn{n_k} be the number of continuing ancestral lineages,
#' \eqn{n_\omega} the number of additional descendant lineages, and
#' \eqn{n_\mu} the number of extinct lineages. Let \eqn{s_k(t_0)} be the
#' sum of trait values for continuing lineages at the beginning of the
#' interval, and \eqn{s_k(t_1)} the sum of their assigned descendant-mean
#' trait values at the end of the interval. Let \eqn{s_\omega} be the sum
#' of assigned trait values for additional descendant lineages, and
#' \eqn{s_\mu} the sum of trait values for extinct lineages at \eqn{t_0}.
#'
#' The extinction contribution is:
#'
#' \deqn{
#' \Delta x_e =
#' \frac{
#'   \frac{n_\mu}{n_k}s_k(t_0) - s_\mu
#' }{
#'   n_k + n_\mu
#' }
#' }
#'
#' Equivalently:
#'
#' \deqn{
#' \Delta x_e =
#' \frac{n_\mu}{n_k+n_\mu}
#' \left(
#'   \frac{s_k(t_0)}{n_k} -
#'   \frac{s_\mu}{n_\mu}
#' \right)
#' }
#'
#' The anagenetic contribution is:
#'
#' \deqn{
#' \Delta x_a =
#' \frac{s_k(t_1)-s_k(t_0)}{n_k}
#' }
#'
#' The cladogenetic contribution is:
#'
#' \deqn{
#' \Delta x_c =
#' \frac{
#'   s_\omega - \frac{n_\omega}{n_k}s_k(t_1)
#' }{
#'   n_k + n_\omega
#' }
#' }
#'
#' Equivalently:
#'
#' \deqn{
#' \Delta x_c =
#' \frac{n_\omega}{n_k+n_\omega}
#' \left(
#'   \frac{s_\omega}{n_\omega} -
#'   \frac{s_k(t_1)}{n_k}
#' \right)
#' }
#'
#' If \eqn{n_\mu = 0} or \eqn{n_\omega = 0}, the corresponding extinction
#' or cladogenetic contribution is zero, respectively. The decomposition
#' requires at least one continuing ancestral lineage
#' (\eqn{n_k > 0}); the function stops if none are present.
#'
#' The signs of the contributions indicate the direction of their effects:
#' \itemize{
#'   \item \strong{Extinction:} Positive when extinct lineages have lower
#'   mean trait values than continuing lineages at \eqn{t_0}, and negative
#'   when they have higher values.
#'   \item \strong{Anagenesis:} Positive when the mean trait value of
#'   continuing lineages increases between time slices, and negative when
#'   it decreases.
#'   \item \strong{Cladogenesis:} Positive when additional descendant
#'   lineages have higher mean assigned trait values than continuing
#'   lineages at \eqn{t_1}, and negative when they have lower values.
#' }
#'
#' The three components sum to the observed change in the mean trait value:
#'
#' \deqn{
#' \Delta x = \Delta x_e + \Delta x_a + \Delta x_c
#' }
#'
#' Cumulative contributions are calculated as running sums of their
#' respective interval contributions. Let \eqn{m} denote the number of
#' elapsed intervals from the initial time slice:
#'
#' \deqn{
#' x_a(m) = \sum_{j=1}^{m} \Delta x_{a,j}
#' }
#'
#' \deqn{
#' x_e(m) = \sum_{j=1}^{m} \Delta x_{e,j}
#' }
#'
#' \deqn{
#' x_c(m) = \sum_{j=1}^{m} \Delta x_{c,j}
#' }
#'
#' The reconstructed mean trait value at slice \eqn{m} is therefore:
#'
#' \deqn{
#' x(m) = x_0 + x_a(m) + x_e(m) + x_c(m)
#' }
#'
#' where \eqn{x_0} is the mean trait value at the initial time slice.
#' By construction, \eqn{x(m)} equals the observed mean trait value at
#' slice \eqn{m}. The combined contribution of anagenesis and cladogenesis
#' is:
#'
#' \deqn{
#' x_{ac}(m) = x_a(m) + x_c(m)
#' }
#'
#' This represents the cumulative change associated with anagenesis and
#' cladogenesis, excluding extinction.
#'
#' The proportions of the observed change attributed to each component are
#' calculated separately for each interval:
#'
#' \deqn{
#' p_a = \frac{\Delta x_a}{\Delta x}, \qquad
#' p_e = \frac{\Delta x_e}{\Delta x}, \qquad
#' p_c = \frac{\Delta x_c}{\Delta x}
#' }
#'
#' These proportions describe the relative contributions to the change in
#' the mean for each interval. They are not independent estimates of
#' variance explained or causal effects. Proportions are undefined when the
#' observed interval change is zero and may become unstable when it is close
#' to zero. Individual proportions may also be negative or exceed one when
#' components contribute in opposing directions.
#'
#' The temporal resolution of the analysis depends on the number of time
#' slices. Events occurring entirely between successive slices, such as the
#' origin and extinction of a short-lived lineage, may not be detected.
#' Increasing the number of slices can improve the resolution of these
#' events, although estimated contributions may remain sensitive to slice
#' number.
#'
#'
#' @references
#' Quintero, I., 2025. The diffused evolutionary dynamics of
#' morphological novelty. Proceedings of the National Academy of
#' Sciences, 122(18), p.e2425573122.
#'
#' @examples
#' ## Simulate a tree and data
#' set.seed(109)
#' tree <- sim_g_tree(
#'     b = 0.2, n = 10000, t = 200,
#'     ext = TRUE, ext_t = 100, ext_s = 0.9
#' )
#' tree$edge.length <- unlist(lapply(
#'     tree$edge.length,
#'     function(x) x + runif(1, 0, 1)
#' ))
#' tree <- treeSlice(tree, 190, orientation = "rootwards")
#' tree$edge.length <- (
#'     tree$edge.length / max(node.depth.edgelength(tree))
#' ) * 100
#' tree <- keep.tip(tree, sample(1:Ntip(tree), 50))
#' tree <- ladderize(tree)
#' tree$edge.length <- (
#'     tree$edge.length / max(node.depth.edgelength(tree))
#' ) * 100
#' x <- fastBM(tree, a = 10, mu = 0.2)
#'
#' ## Plot phenogram and mean trait change through time
#' par(mfrow = c(2, 1))
#' par(mar = c(2, 4.2, 0.5, 1))
#' phenogram(
#'     tree = tree, x,
#'     ftype = "off", xlab = "", ylab = "Trait_x"
#' )
#'
#' res <- sp_sorting(tree, x, anc = NULL, 100)
#'
#' par(mar = c(4.2, 4.2, 0.5, 1))
#' plot_range <- range(
#'     res$timeslice[, c("x", "xa", "xc", "xe")],
#'     na.rm = TRUE
#' )
#' plot(
#'     res$timeslice$time, res$timeslice$x,
#'     type = "n",
#'     xlim = c(0, max(res$timeslice$time)),
#'     ylim = plot_range,
#'     xlab = "Time",
#'     ylab = "Trait_x"
#' )
#' lines(res$timeslice$time, res$timeslice$x,
#'     col = "red"
#' )
#' lines(res$timeslice$time, res$timeslice$xa,
#'     col = "blue"
#' )
#' lines(res$timeslice$time, res$timeslice$xc,
#'     col = "purple"
#' )
#' lines(res$timeslice$time, res$timeslice$xe,
#'     col = "orange"
#' )
#'
#' legend(
#'     "topleft",
#'     legend = c("x", "xa", "xc", "xe"),
#'     col = c("red", "blue", "purple", "orange"),
#'     lty = 1, cex = 0.8,
#'     box.lty = 0, inset = 0.001
#' )
#' par(mfrow = c(1, 1))
#' @export


sp_sorting <- function(tree, x, anc = NULL, slices) {
    # --------------------------------------------------------
    # 1. Validate inputs and generate timeslices
    # --------------------------------------------------------

    if (!inherits(tree, "phylo")) {
        stop("tree must be of class 'phylo'")
    }

    if (length(slices) != 1 || is.na(slices) ||
        slices < 1 || slices != as.integer(slices)) {
        stop("slices must be a positive integer")
    }

    if (is.null(names(x))) {
        names(x) <- tree$tip.label
        warning("x had no names; assuming order matches tree$tip.label")
    }

    if (!all(tree$tip.label %in% names(x))) {
        stop("x must contain values for every tip in the tree")
    }

    x <- x[tree$tip.label]

    if (any(!is.finite(x))) {
        stop("x must contain finite trait values for every tip")
    }

    tslice <- anc_timeslice(
        tree = tree,
        x = x,
        slices = slices,
        anc = anc
    )

    root_x <- as.numeric(tslice[[1]])

    if (length(root_x) != 1 || !is.finite(root_x)) {
        stop("Could not obtain a valid root trait value")
    }

    desc_edges <- get_descendant_edges(tree)

    # --------------------------------------------------------
    # 2. Calculate Quintero's decomposition for each interval
    # --------------------------------------------------------

    interval_results <- vector("list", length(tslice) - 1)

    for (i in 2:length(tslice)) {
        x_t0 <- tslice[[i - 1]]
        x_t1 <- tslice[[i]]

        if (length(x_t1) == 0) {
            stop("No lineages present at timeslice ", i - 1)
        }

        # Observed change in the mean
        delta_x <- mean(x_t1) - mean(x_t0)

        # ----------------------------------------------------
        # Identify descendants of each lineage at t0
        # ----------------------------------------------------

        if (i == 2) {
            # The root is treated as a single ancestral lineage.
            # All lineages at t1 are its descendants.

            t0_values <- root_x
            descendant_values <- list(as.numeric(x_t1))
        } else {
            edge_ids <- as.integer(names(x_t0))

            t0_values <- as.numeric(x_t0)

            descendant_values <- lapply(edge_ids, function(edge_id) {
                descendants <- desc_edges[[edge_id]]

                x_t1[
                    names(x_t1) %in% as.character(descendants)
                ] |> as.numeric()
            })
        }

        # Number of descendants of each lineage
        n_desc <- lengths(descendant_values)

        # ----------------------------------------------------
        # Classify lineages
        # ----------------------------------------------------

        # Continuing lineages: at least one descendant
        continuing <- n_desc > 0

        # Extinct lineages: no descendants
        extinct <- n_desc == 0

        # ----------------------------------------------------
        # Calculate the anagenetic component
        # ----------------------------------------------------

        # One representative per continuing ancestral lineage.
        # For speciating lineages, use the mean of their descendants.

        a0 <- t0_values[continuing]

        a1 <- vapply(
            descendant_values[continuing],
            mean,
            numeric(1)
        )

        n_a <- length(a0)

        if (n_a == 0) {
            stop(
                "No continuing ancestral lineages at interval ",
                i - 1, " to ", i
            )
        }

        s_a0 <- sum(a0)
        s_a1 <- sum(a1)

        delta_xa <- (s_a1 - s_a0) / n_a

        # ----------------------------------------------------
        # Calculate the speciation component
        # ----------------------------------------------------

        # Every descendant beyond the first is an additional
        # lineage. Each is assigned the mean trait value of
        # the descendants of its ancestral lineage.

        n_omega <- sum(pmax(n_desc[continuing] - 1, 0))

        s_omega <- sum(vapply(
            descendant_values[continuing],
            function(z) {
                (length(z) - 1) * mean(z)
            },
            numeric(1)
        ))

        delta_xomega <- (
            s_omega - (n_omega / n_a) * s_a1
        ) / (n_a + n_omega)

        # ----------------------------------------------------
        # Calculate the extinction component
        # ----------------------------------------------------

        # Extinct lineages are represented by their trait
        # values at t0.

        mu0 <- t0_values[extinct]

        n_mu <- length(mu0)
        s_mu <- sum(mu0)

        delta_xmu <- (
            (n_mu / n_a) * s_a0 - s_mu
        ) / (n_a + n_mu)

        # ----------------------------------------------------
        # Calculate relative contributions
        # ----------------------------------------------------

        # These are contribution / total change.
        # They are undefined when total change is zero.

        safe_prop <- function(component, total) {
            tol <- .Machine$double.eps *
                max(1, abs(component), abs(total))

            if (abs(total) <= tol) {
                return(NA_real_)
            }

            component / total
        }

        prop_xa <- safe_prop(delta_xa, delta_x)
        prop_xomega <- safe_prop(delta_xomega, delta_x)
        prop_xmu <- safe_prop(delta_xmu, delta_x)

        # ----------------------------------------------------
        # Check that components reconstruct total change
        # ----------------------------------------------------

        component_sum <- delta_xa +
            delta_xomega +
            delta_xmu

        if (abs(component_sum - delta_x) >
            1e-8 * max(1, abs(delta_x))) {
            warning(
                "Decomposition does not reconstruct total change ",
                "in interval ", i - 1, " to ", i
            )
        }

        # Store interval results
        interval_results[[i - 1]] <- data.frame(
            delta_x = delta_x,
            delta_xa = delta_xa,
            delta_xe = delta_xmu,
            delta_xc = delta_xomega,
            prop_xa = prop_xa,
            prop_xe = prop_xmu,
            prop_xc = prop_xomega,
            n_a = n_a,
            n_omega = n_omega,
            n_mu = n_mu
        )
    }

    # --------------------------------------------------------
    # 3. Combine interval results
    # --------------------------------------------------------

    interval_results <- do.call(rbind, interval_results)

    rownames(interval_results) <- NULL

    # --------------------------------------------------------
    # 4. Calculate cumulative contributions
    # --------------------------------------------------------

    cum_xa <- c(
        root_x,
        root_x + cumsum(interval_results$delta_xa)
    )

    cum_xc <- c(
        0,
        cumsum(interval_results$delta_xc)
    )

    cum_xe <- c(
        0,
        cumsum(interval_results$delta_xe)
    )

    # --------------------------------------------------------
    # 5. Calculate observed mean and standard deviation
    # --------------------------------------------------------

    mean_x <- vapply(tslice, mean, numeric(1))

    sd_x <- vapply(tslice, function(z) {
        if (length(z) > 1) sd(z) else 0
    }, numeric(1))

    # --------------------------------------------------------
    # 6. Assemble final output
    # --------------------------------------------------------

    res <- data.frame(
        time = seq(
            from = 0,
            to = max(node.depth.edgelength(tree)),
            length.out = slices + 1
        ),
        delta_x = c(NA, interval_results$delta_x),
        delta_xa = c(NA, interval_results$delta_xa),
        delta_xe = c(NA, interval_results$delta_xe),
        delta_xc = c(NA, interval_results$delta_xc),
        prop_xa = c(NA, interval_results$prop_xa),
        prop_xe = c(NA, interval_results$prop_xe),
        prop_xc = c(NA, interval_results$prop_xc),
        n_a = c(NA, interval_results$n_a),
        n_omega = c(NA, interval_results$n_omega),
        n_mu = c(NA, interval_results$n_mu),
        xa = cum_xa,
        xe = cum_xe,
        xc = cum_xc,
        xac = cum_xa + cum_xc,
        x = mean_x,
        x_sd = sd_x
    )

    # --------------------------------------------------------
    # 7. Calculate summary statistics
    # --------------------------------------------------------

    prop_xac <- (
        interval_results$delta_xa +
            interval_results$delta_xc
    ) / interval_results$delta_x

    mean_or_na <- function(z) {
        if (all(is.na(z))) {
            return(NA_real_)
        }
        mean(z, na.rm = TRUE)
    }

    sum_stats <- c(
        prop_xa = mean_or_na(res$prop_xa[-1]),
        prop_xe = mean_or_na(res$prop_xe[-1]),
        prop_xc = mean_or_na(res$prop_xc[-1]),
        prop_xac = mean_or_na(prop_xac)
    )

    # --------------------------------------------------------
    # 8. Return results
    # --------------------------------------------------------

    return(list(
        "mean components" = sum_stats,
        "timeslice" = res
    ))
}


#' Get Node Ages
#'
#' Function that estimates ancestral trait values along each edge of a phylogenetic tree, based on a continuous trait and a user-specified number of time slices.
#' @param tree 	an object of class 'phylo'.
#' @return Returns a numeric vector of internal node ages, where names() are node numbers.
#' @details This function calculates the ages of internal nodes in a phylogenetic tree with branch lengths and a specified root time. It computes the distance from the root to each internal node and converts these distances into absolute ages by subtracting them from the root time.
#' @examples
#' data(vert_data)
#' get_node_ages(vert_data)
#' @export

get_node_ages <- function(tree) {
    # Check: phylo object
    if (!inherits(tree, "phylo")) {
        stop("tree must be an object of class 'phylo'")
    }

    # Check: branch lengths
    if (is.null(tree$edge.length)) {
        stop("tree must have branch lengths")
    }

    # Check: root.time
    if (is.null(tree$root.time)) {
        stop("tree must have a 'root.time' element")
    }

    if (!is.numeric(tree$root.time) || length(tree$root.time) != 1) {
        stop("'root.time' must be a single numeric value")
    }

    root.time <- tree$root.time

    # Distance from root to all nodes
    ndel <- ape::node.depth.edgelength(tree)

    # Internal nodes only
    node_ages <- tail(ndel, ape::Nnode(tree))

    # Convert distances to absolute ages
    node_ages <- abs(node_ages - root.time)

    names(node_ages) <- seq_len(ape::Nnode(tree)) + length(tree$tip.label)

    return(node_ages)
}


#' Construct a maximum-likelihood time-scaling model
#'
#' Constructs a model object for maximum-likelihood time-scaling of a phylogenetic tree using fossil tip ages and node age calibrations. The returned model can be passed to \code{fit_timescale_ml()} to estimate divergence times and branch-specific evolutionary rates.
#'
#' @param tree a phylogenetic tree of class \code{"phylo"} with branch lengths proportional to evolutionary change.
#' @param tip_ages a numeric vector giving the ages of the tree tips. The vector should have length \code{Ntip(tree)} and be ordered to match \code{tree$tip.label}.
#' @param calibrations a list of node age calibration distributions indexed by node number. Uncalibrated nodes should be assigned \code{NULL}.
#' @param replace_zeros logical indicating whether zero-length branches should be replaced with a small positive value before fitting.
#' @param sigma_min positive minimum standard deviation for log-rates. The profiled log-rate variance is constrained to be at least `sigma_min^2`, preventing variance collapse. Set to `NULL` to disable the constraint. The default is `0.01` (provisional; assess sensitivity for your application).
#' @param root_max_age optional finite upper bound on the root age, in the same time units and age coordinate as `tip_ages` and the calibrations. The default `NULL` leaves the root unbounded above unless it has a uniform calibration, whose maximum is always a hard upper bound.
#'
#' @return An object of class \code{"timescale_ml"} containing the phylogeny, tip ages, calibrations and information required for maximum-likelihood optimisation.
#'
#' @details
#' This function estimates divergence times by maximum likelihood from a phylogenetic tree whose branch lengths represent accumulated evolutionary change (e.g. numbers of substitutions or morphological character-state changes), together with one or more calibrations constraining the ages of internal nodes. Divergence times are estimated under an explicit statistical model of evolutionary rate variation across branches.
#'
#' \strong{Rationale}
#'
#' This function was developed to address the lack of a fast, statistically principled, and generally applicable method for \emph{a posteriori} time-scaling of phylogenetic trees, for use in downstream analyses such as ancestral state estimation, diversification analyses and comparative methods. Existing approaches broadly fall into three categories, summarised below alongside the method implemented here.
#'
#' \strong{1. Deterministic time redistribution}
#'
#' Deterministic methods redistribute time across a tree without reference to an explicit statistical model. A widely used example is the \code{"equal"} method implemented in \code{paleotree::timePaleoPhy()}.
#'
#' Under this approach, internal nodes are initially assigned the age of their oldest descendant, and the root age is then increased by a user-specified amount. This additional time is propagated outward from the root and divided equally among descendant branches at each branching event, with branches processed in order of increasing topological distance from the root — shallower branches are updated before deeper ones.
#'
#' Advantages:
#' \itemize{
#' \item Fast.
#' \item Simple to understand and implement.
#' \item Does not require additional data or model assumptions.
#' }
#'
#' Limitations:
#' \itemize{
#' \item Branch lengths are determined solely by the redistribution algorithm.
#' \item The observed amount of evolutionary change is ignored.
#' \item Branch lengths are not inferred under an explicit statistical model.
#' \item Numerous biologically implausible short branches may be produced.
#' }
#'
#' \strong{2. Fossil preservation models}
#'
#' Fossil preservation methods estimate divergence times using probabilistic models of branching, extinction and fossil sampling. A representative example is \code{paleotree::cal3TimePaleoPhy()}.
#'
#' Advantages:
#' \itemize{
#' \item Branch durations represent estimates of unsampled evolutionary history.
#' \item Divergence times are inferred under an explicit probabilistic model.
#' \item Computationally efficient.
#' }
#'
#' Limitations:
#' \itemize{
#' \item The observed amount of evolutionary change is not incorporated into the dating procedure.
#' \item Reliable estimates of branching, extinction and sampling rates are often unavailable unless the fossil record of the study group is exceptionally well characterised.
#' }
#'
#' \strong{3. Bayesian divergence-time estimation}
#'
#' Bayesian methods estimate topology, divergence times and model parameters jointly from the character data, under explicit models of character evolution, tree diversification and clock variation. Alternatively, the topology may be fixed, allowing \emph{a posteriori} estimation of divergence times within the same probabilistic framework.
#'
#' Advantages:
#' \itemize{
#' \item Integrates all available sources of information within a coherent statistical framework.
#' \item Simultaneously estimates divergence times, evolutionary rates and model parameters.
#' \item Represents the current state of the art for divergence-time estimation.
#' }
#'
#' Limitations:
#' \itemize{
#' \item Computationally intensive.
#' \item Analyses may require many hours, days or even months to complete.
#' \item Often requires high-performance computing resources.
#' \item This computational cost may be unnecessary for many downstream analyses.
#' }
#'
#' \strong{4. The present method}
#'
#' The method implemented here is intended to bridge the gap between deterministic redistribution methods and Bayesian divergence-time estimation. It combines the observed amount of evolutionary change with external calibrations to estimate divergence times under an explicit statistical model of evolutionary rate variation.
#'
#' Advantages:
#' \itemize{
#' \item Estimates divergence times by maximum likelihood rather than Markov chain Monte Carlo.
#' \item Uses the observed amount of evolutionary change when estimating node ages.
#' \item Incorporates external node-age calibrations through explicit calibration likelihoods.
#' \item Does not require estimates of branching, extinction or fossil sampling rates.
#' \item Computationally efficient while retaining a biologically interpretable model of evolutionary rate variation.
#' }
#'
#' Limitations:
#' \itemize{
#' \item Currently limited to the implemented models of rate variation.
#' \item The extent to which maximum-likelihood estimates approximate Bayesian relaxed-clock analyses remains to be evaluated.
#' }
#'
#' \strong{Model}
#'
#' The topology and the observed amount of evolutionary change on each branch of the input tree are treated as fixed throughout the optimisation. Only the ages of the internal nodes are estimated.
#'
#' The method assumes that the observed evolutionary change along each branch is the product of the branch duration and the branch-specific evolutionary rate:
#'
#' \deqn{
#' \mathrm{change}_i = \mathrm{rate}_i \times \mathrm{duration}_i
#' }
#'
#' The amount of evolutionary change on each branch is fixed by the input tree. Branch durations are determined by the unknown node ages, and branch-specific evolutionary rates are therefore implied by:
#'
#' \deqn{
#' \mathrm{rate}_i =
#' \frac{\mathrm{change}_i}{\mathrm{duration}_i}
#' }
#'
#' Because only the product of evolutionary rate and branch duration is observed, these two quantities cannot be estimated independently. This identifiability problem is resolved by combining two sources of information:
#'
#' \itemize{
#' \item External calibration information, which constrains the absolute ages of selected nodes.
#' \item An explicit statistical model describing how evolutionary rates vary across branches.
#' }
#'
#' In the current implementation, branch-specific rates are assumed to be independent draws from a lognormal distribution.
#'
#' \strong{Optimisation parameters}
#'
#' The optimisation is performed over a vector of unconstrained parameters, \code{theta}, containing one parameter for each internal node. These parameters are \emph{not} the node ages themselves. Instead, they provide an unconstrained parameterisation that guarantees every candidate solution satisfies the temporal constraints imposed by the tree topology and any calibration minima.
#'
#' Direct optimisation of node ages is difficult because every node must simultaneously:
#'
#' \itemize{
#' \item Be older than all of its descendants.
#' \item Be younger than its parent.
#' \item Satisfy any specified minimum calibration age.
#' \item Remain younger than any hard maximum imposed by a uniform calibration.
#' }
#'
#' Standard optimisation routines such as \code{optim()} are designed for unconstrained optimisation and do not naturally enforce these relationships. To avoid the need for constrained optimisation, unconstrained parameters are instead transformed into valid node ages.
#'
#' The root node has no parent to bound its age from above, and so is parameterised separately. If a finite hard upper bound applies (from `root_max_age` and/or a uniform calibration on the root), a logistic transformation constrains the root age to the interval between its minimum permissible age and the tightest upper bound. Otherwise, its age is the minimum permissible root age plus \eqn{\exp(\theta_1)}. Any hard upper bound must exceed the minimum permissible root age.
#'
#' All remaining internal nodes are parameterised relative to their parent. A node's effective upper bound is the younger of its parent's age and its uniform calibration maximum, if it has a uniform calibration. Gamma and exponential `age_max` values are soft maxima and do not constrain this upper bound. Each parameter is mapped onto the interval \eqn{(0,1)} using the logistic transformation:
#'
#' \deqn{
#' u_i =
#' \frac{1}{1+\exp(-\theta_i)}
#' }
#'
#' Node ages are then calculated as:
#'
#' \deqn{
#' \mathrm{age}_i
#' =
#' \mathrm{minimum\_age}_i
#' +
#' u_i
#' \left(
#' \mathrm{upper\_age}_i
#' -
#' \mathrm{minimum\_age}_i
#' \right)
#' }
#'
#' where \eqn{\mathrm{minimum\_age}_i} is the oldest age permitted by descendant ages and any minimum calibration. The effective upper age is the parent's age, reduced to the node's uniform-calibration maximum when one exists.
#'
#' Because \eqn{u_i} is always strictly between 0 and 1, every node age is guaranteed to fall strictly between its minimum permissible age and its effective upper age. This upper age is never older than the parent and respects any uniform-calibration maximum, so the transformation avoids proposing ages outside the hard temporal bounds.
#'
#' \strong{Rate model}
#'
#' Once a candidate set of node ages has been proposed, branch durations are determined immediately, and branch-specific evolutionary rates follow by dividing the observed evolutionary change by the inferred branch duration. Branch rates are therefore not optimisation parameters in their own right; they are entirely implied by the proposed node ages.
#'
#' If `sigma_min` is supplied, the standard deviation of log-rates is constrained to be at least this value. This prevents the profiled likelihood from diverging when the implied branch rates become identical. The fit reports both the unconstrained variance estimate (`sigma2_mle`) and the variance used in the likelihood (`sigma2`), and flags when the constraint is active. Because this is a substantive constraint on rate heterogeneity, users should assess sensitivity to plausible values. The default of 0.01 is provisional and should be validated for the intended applications.
#'
#' The current implementation assumes that the logarithm of the branch rates follows a normal distribution:
#'
#' \deqn{
#' \log(\mathrm{rate}_i)
#' \sim
#' N(\mu,\sigma^2)
#' }
#'
#' The parameters \eqn{\mu} and \eqn{\sigma^2} describe the mean and variance of this log-rate distribution. Rather than being optimised numerically alongside the node ages, they are estimated analytically at every likelihood evaluation, using the closed-form maximum likelihood estimators for the mean and variance of a normal distribution.
#'
#' The optimisation therefore uses a profile likelihood:
#'
#' \itemize{
#' \item The optimiser searches only over the node-age parameter vector, \code{theta}.
#' \item At each likelihood evaluation, the branch rates implied by the current node ages are calculated.
#' \item The maximum likelihood estimates of \eqn{\mu} and \eqn{\sigma^2} for those rates are substituted directly into the likelihood.
#' }
#'
#' This reduces the optimisation from \eqn{n_{\mathrm{node}}+2} parameters to \eqn{n_{\mathrm{node}}} parameters, without approximation, since the normal MLEs used are exact.
#'
#' \strong{Likelihood}
#'
#' The objective function is the sum of two independent components: a rate likelihood and a calibration likelihood.
#'
#' \deqn{
#' \log L
#' =
#' \log L_{\mathrm{rates}}
#' +
#' \log L_{\mathrm{calibrations}}
#' }
#'
#' \emph{Rate likelihood}
#'
#' The rate likelihood measures how well the branch rates implied by the current node ages conform to the assumed lognormal distribution:
#'
#' \deqn{
#' \log L_{\mathrm{rates}}
#' =
#' \sum_i
#' \log
#' f_{\mathrm{LN}}
#' (\mathrm{rate}_i;\mu,\sigma^2)
#' }
#'
#' Node ages that imply branch rates consistent with a single, common lognormal distribution receive a higher likelihood than those that require unusually heterogeneous or extreme rates on particular branches.
#'
#' \emph{Calibration likelihood}
#'
#' Calibration information contributes an independent likelihood term:
#'
#' \deqn{
#' \log L_{\mathrm{calibrations}}
#' =
#' \sum_j
#' \log
#' f_j(\mathrm{age}_j)
#' }
#'
#' where \eqn{f_j} is the calibration density assigned to node \eqn{j} (currently uniform, exponential or gamma).
#'
#' The calibration likelihood supplies the information needed to estimate the absolute timescale of the tree. Without it, the rate likelihood alone is insensitive to the absolute scale of the tree: rescaling every branch duration by a constant factor rescales every branch rate by the reciprocal constant, which shifts the mean log-rate, \eqn{\mu}, but leaves the variance, \eqn{\sigma^2}, unchanged. Since \eqn{\mu} is profiled out of the likelihood, this shift has no effect on \eqn{\log L_{\mathrm{rates}}}. The rate likelihood therefore only informs the \emph{relative} pattern of rate variation across the tree, while at least one calibration is required to anchor the tree to an absolute timescale.
#'
#' \strong{Current implementation and future extensions}
#'
#' The inferred time tree maximises the combined rate and calibration likelihoods and therefore represents the maximum-likelihood estimate under the assumed model of evolutionary rate variation and the specified calibrations.
#'
#' Unlike classical penalised-likelihood dating methods, the preference for smooth rate variation here does not arise from an arbitrary smoothing parameter. Instead, it follows directly from an explicit probabilistic model of branch rates, with the degree of rate variation estimated from the data by maximum likelihood.
#'
#' \strong{Current implementation}
#'
#' The inferred time tree maximises the combined rate and calibration likelihoods and therefore represents the maximum-likelihood estimate under the assumed model of evolutionary rate variation and the specified calibrations.
#'
#' Unlike classical penalised-likelihood dating methods, the preference for smooth rate variation here does not arise from an arbitrary smoothing parameter. Instead, it follows directly from an explicit probabilistic model of branch rates, with the degree of rate variation estimated from the data by maximum likelihood.
#'
#' The current implementation assumes an uncorrelated lognormal relaxed-clock model, in which branch-specific evolutionary rates are assumed to vary independently among branches.
#'
#' \strong{Future extensions}
#'
#' The framework has been designed to accommodate alternative models of rate variation. Planned extensions include:
#'
#' \itemize{
#' \item An autocorrelated relaxed-clock model, in which neighbouring branches are expected to have similar evolutionary rates, because rates evolve gradually through the tree rather than independently on each branch.
#' \item A strict-clock model, in which all branches are constrained to share a single common evolutionary rate.
#' }
#'
#' These alternative models represent different biological hypotheses about how evolutionary rates evolve, while retaining the same maximum-likelihood framework for estimating divergence times and for comparing competing models of rate evolution.
#'
#' @examples
#' tree <- KeatingDonoghueTree
#'
#' calibrations <- vector("list", Ntip(tree) + Nnode(tree))
#'
#' calibrations[[22]] <- gamma_calib(
#'     age_min = 516.1,
#'     age_max = 636.1,
#'     shape = 1.2,
#'     position = 0.99
#' )
#'
#' calibrations[[24]] <- gamma_calib(
#'     age_min = 461.1,
#'     age_max = 636.1,
#'     shape = 1,
#'     position = 0.99
#' )
#'
#' model <- timescale_ml(
#'     tree = tree,
#'     tip_ages = tree$tip_ages,
#'     calibrations = calibrations,
#'     replace_zeros = TRUE
#' )
#'
#' fit <- fit_timescale_ml(model)
#' plot(fit$tree)
#' axisPhylo()
#'
#' @export

###############################################################################
## timescale_ml.R
##
## Maximum-likelihood time-scaling of phylogenetic trees
##
## Version: 1.3
###############################################################################


# ==============================================================================
# Construct a timescale_ml model
#
# Validates the input tree and associated data, constructs lookup tables for the
# tree topology, computes recursive minimum node ages and returns a model object
# used throughout the optimisation.
# ==============================================================================
timescale_ml <- function(tree,
                         tip_ages,
                         calibrations,
                         replace_zeros = TRUE,
                         sigma_min = 0.01,
                         root_max_age = NULL) {
    ## Validate tree

    if (is.null(tree$edge.length)) {
        stop("The tree must have branch lengths.")
    }

    if (any(tree$edge.length < 0)) {
        stop("Negative branch lengths are not permitted.")
    }

    if (any(tree$edge.length == 0)) {
        if (!replace_zeros) {
            stop(
                "The tree contains zero-length branches. ",
                "These imply a branch-specific evolutionary rate of zero, ",
                "which is incompatible with the lognormal rate model. ",
                "Set replace_zeros = TRUE to replace zero-length branches ",
                "with a small positive value."
            )
        }

        tree_height <- max(ape::node.depth.edgelength(tree))
        epsilon <- tree_height / 1000

        n_zero <- sum(tree$edge.length == 0)

        tree$edge.length[tree$edge.length == 0] <- epsilon

        message(
            "Replaced ", n_zero,
            " zero-length branch",
            if (n_zero != 1) "es" else "",
            " with branch lengths of ", signif(epsilon, 3), "."
        )
    }

    ## Validate tip ages

    if (length(tip_ages) != ape::Ntip(tree)) {
        stop("'tip_ages' must have length Ntip(tree).")
    }

    if (any(!is.finite(tip_ages))) {
        stop("'tip_ages' must contain only finite values.")
    }

    ## Validate optional constraints

    if (!is.null(sigma_min)) {
        if (length(sigma_min) != 1L || !is.finite(sigma_min) || sigma_min <= 0) {
            stop("'sigma_min' must be NULL or a single finite positive number.")
        }
    }

    if (!is.null(root_max_age)) {
        if (length(root_max_age) != 1L || !is.finite(root_max_age)) {
            stop("'root_max_age' must be NULL or a single finite number.")
        }
    }

    ## Ensure postorder traversal

    tree <- ape::reorder.phylo(tree, "postorder")

    n_tip <- ape::Ntip(tree)
    n_node <- ape::Nnode(tree)

    ## Validate calibrations

    if (!is.list(calibrations)) {
        stop("'calibrations' must be a list.")
    }

    if (length(calibrations) > (n_tip + n_node)) {
        stop(sprintf(
            "'calibrations' must have length <= %d (= Ntip + Nnode).",
            n_tip + n_node
        ))
    }

    length(calibrations) <- n_tip + n_node

    ## Calibrations may only be attached to internal nodes
    for (i in which(!vapply(calibrations, is.null, logical(1)))) {
        if (i <= n_tip) {
            stop("Calibrations may only be specified for internal nodes.")
        }
    }

    ## At least one calibration is required
    if (!any(!vapply(calibrations, is.null, logical(1)))) {
        stop(
            "At least one node calibration must be supplied. ",
            "Without calibrations, the absolute ages of internal nodes are ",
            "not identifiable."
        )
    }

    ## Parent-child relationships

    parent <- tree$edge[, 1]
    child <- tree$edge[, 2]

    children <- split(child, parent)

    parent_of <- integer(n_tip + n_node)
    parent_of[child] <- parent

    ## Root

    root <- setdiff(parent, child)

    stopifnot(length(root) == 1)

    root <- root[[1]]

    parent_of[root] <- NA_integer_

    ## Internal node orderings

    internal_nodes_postorder <- unique(parent)

    preorder_tree <- ape::reorder.phylo(tree, "cladewise")

    internal_nodes_preorder <- unique(preorder_tree$edge[, 1])

    ## Build model

    model <- list(
        tree = tree,
        n_tip = n_tip,
        n_node = n_node,
        parent = parent,
        child = child,
        children = children,
        parent_of = parent_of,
        root = root,
        internal_nodes_postorder = internal_nodes_postorder,
        internal_nodes_preorder = internal_nodes_preorder,
        tip_ages = tip_ages,
        calibrations = calibrations,
        changes = tree$edge.length,
        sigma_min = sigma_min,
        root_max_age = root_max_age
    )

    ## Recursive minimum ages

    model$minimum_ages <- compute_lower_bounds(model)

    if (!is.null(model$root_max_age) &&
        model$root_max_age <= model$minimum_ages[model$root]) {
        stop(
            "'root_max_age' must be greater than the minimum permissible root age (",
            signif(model$minimum_ages[model$root], 6), ")."
        )
    }

    class(model) <- "timescale_ml"

    model
}

# ==============================================================================
# Compute recursive minimum node ages
#
# Computes the youngest permissible age for every node in the tree. For each
# internal node, the minimum age is defined recursively as the maximum of
# (i) its hard minimum calibration age (if present), and
# (ii) the minimum ages of its immediate children. Tip minimum ages are simply
# their fixed ages. The resulting minimum ages define the lower boundary of the
# feasible parameter space used by the optimisation.
# ==============================================================================
compute_lower_bounds <- function(model) {
    ## Initialise minimum ages

    minimum_ages <- numeric(model$n_tip + model$n_node)

    ## Tip ages are fixed

    minimum_ages[seq_len(model$n_tip)] <- model$tip_ages

    ## Process internal nodes in postorder (youngest → oldest)

    for (node in model$internal_nodes_postorder) {
        ## Youngest permissible age implied by descendants

        child_minimum_ages <-
            minimum_ages[
                model$children[[as.character(node)]]
            ]

        ## Hard minimum from calibration (if present)

        calib <- model$calibrations[[node]]

        calib_min <- if (is.null(calib)) {
            -Inf
        } else {
            calib$age_min
        }

        ## Youngest permissible age

        minimum_ages[node] <-
            max(
                calib_min,
                child_minimum_ages
            )

        ## Uniform calibration maxima are hard support limits. The minimum
        ## permissible age must be strictly younger than this maximum, otherwise
        ## no positive-duration temporal placement exists for this node.
        uniform_max <- uniform_calibration_max_age(model, node)
        if (is.finite(uniform_max) && minimum_ages[node] >= uniform_max) {
            stop(
                "Infeasible uniform calibration at node ", node, ": age_max (",
                signif(uniform_max, 6), ") must exceed the minimum permissible age (",
                signif(minimum_ages[node], 6), ")."
            )
        }
    }

    ## Sanity check

    if (any(is.na(minimum_ages))) {
        stop("Failed to compute minimum node ages.")
    }

    minimum_ages
}

# ==============================================================================
# Coordinate transformations
# ==============================================================================

## Numerically stable logistic functions

logit <- function(x) {
    if (any(x <= 0 | x >= 1)) {
        stop("logit() requires values strictly between 0 and 1.")
    }

    log(x) - log1p(-x)
}

expit <- function(x) {
    ifelse(x >= 0,
        1 / (1 + exp(-x)),
        exp(x) / (1 + exp(x))
    )
}


# ==============================================================================
# Hard upper bounds from uniform calibrations
#
# Uniform calibration maxima are true support limits. Gamma and exponential
# age_max values are soft maxima and must not constrain node ages.
# ==============================================================================
uniform_calibration_max_age <- function(model, node) {
    calibration <- model$calibrations[[node]]

    if (is.null(calibration) ||
        !identical(calibration$distribution, "uniform")) {
        return(Inf)
    }

    calibration$age_max
}


# Return the tightest hard upper age bound for a node. For non-root nodes this
# also includes the age of the parent. An explicit root_max_age applies only to
# the root, and intersects with any uniform calibration maximum on the root.
node_upper_age <- function(model, node, parent_age = NULL) {
    upper <- uniform_calibration_max_age(model, node)

    if (node == model$root && !is.null(model$root_max_age)) {
        upper <- min(upper, model$root_max_age)
    }

    if (!is.null(parent_age)) {
        upper <- min(upper, parent_age)
    }

    upper
}


# Consistent tolerance for detecting estimates at hard upper boundaries. The
# tiny numerical allowance prevents floating-point round-off from classifying
# an otherwise valid fitted age as outside the bound.
is_near_upper_bound <- function(age, lower, upper, tolerance = 1e-4) {
    if (length(age) != 1L || length(lower) != 1L || length(upper) != 1L ||
        !is.finite(age) || !is.finite(lower) || !is.finite(upper) ||
        upper <= lower || !is.finite(tolerance) || tolerance < 0) {
        return(FALSE)
    }

    range <- upper - lower
    gap <- upper - age
    numerical_allowance <- sqrt(.Machine$double.eps) * range

    gap >= -numerical_allowance && gap <= tolerance * range
}

# ==============================================================================
# Transform optimisation parameters into node ages
# ==============================================================================

# Keep transformed ages strictly inside their feasible intervals despite
# floating-point saturation of expit() or underflow/overflow of exp().
theta_limit <- 20

theta_to_node_ages <- function(theta, model) {
    if (length(theta) != model$n_node) {
        stop("Incorrect number of optimisation parameters.")
    }

    node_ages <- numeric(model$n_tip + model$n_node)

    ## Fixed tip ages
    node_ages[seq_len(model$n_tip)] <- model$tip_ages

    ## Root age. It has a finite upper bound if root_max_age or a uniform
    ## calibration on the root supplies one.
    root <- model$root
    root_min <- model$minimum_ages[root]
    root_upper <- node_upper_age(model, root)

    if (is.finite(root_upper)) {
        root_theta <- pmax(-theta_limit, pmin(theta_limit, theta[1]))
        node_ages[root] <- root_min + expit(root_theta) * (root_upper - root_min)
    } else {
        root_theta <- pmax(-theta_limit, pmin(theta_limit, theta[1]))
        node_ages[root] <- root_min + exp(root_theta)
    }

    ## Remaining internal nodes. A uniform calibration maximum is intersected
    ## with the parent's age, keeping every proposed age inside its hard support.
    for (i in 2:model$n_node) {
        node <- model$internal_nodes_preorder[i]
        parent <- model$parent_of[node]
        lower <- model$minimum_ages[node]
        upper <- node_upper_age(model, node, parent_age = node_ages[parent])

        if (!is.finite(upper) || upper <= lower) {
            stop(structure(
                class = c("treesurgeon_infeasible_ages", "error", "condition"),
                list(
                    message = paste0("No feasible age interval for node ", node, "."),
                    call = NULL
                )
            ))
        }

        bounded_theta <- pmax(-theta_limit, pmin(theta_limit, theta[i]))
        u <- expit(bounded_theta)
        node_ages[node] <- lower + u * (upper - lower)
    }

    node_ages
}

# ==============================================================================
# Transform node ages into optimisation parameters
# ==============================================================================

node_ages_to_theta <- function(node_ages, model) {
    if (length(node_ages) != model$n_tip + model$n_node) {
        stop("'node_ages' must have length Ntip + Nnode.")
    }

    theta <- numeric(model$n_node)

    ## Root
    root <- model$root
    root_min <- model$minimum_ages[root]
    root_upper <- node_upper_age(model, root)

    if (is.finite(root_upper)) {
        root_fraction <-
            (node_ages[root] - root_min) / (root_upper - root_min)

        if (!is.finite(root_fraction) || root_fraction <= 0 || root_fraction >= 1) {
            stop("Root age must be strictly between its lower and upper feasible bounds.")
        }

        theta[1] <- logit(root_fraction)
    } else {
        root_offset <- node_ages[root] - root_min
        if (!is.finite(root_offset) || root_offset <= 0) {
            stop("Root age must be older than its minimum permissible age.")
        }
        theta[1] <- log(root_offset)
    }

    ## Remaining internal nodes
    for (i in 2:model$n_node) {
        node <- model$internal_nodes_preorder[i]
        parent <- model$parent_of[node]
        lower <- model$minimum_ages[node]
        upper <- node_upper_age(model, node, parent_age = node_ages[parent])
        fraction <- (node_ages[node] - lower) / (upper - lower)

        if (!is.finite(fraction) || fraction <= 0 || fraction >= 1) {
            stop(
                "Age for node ", node,
                " must be strictly between its lower and upper feasible bounds."
            )
        }

        theta[i] <- logit(fraction)
    }

    theta
}

# ==============================================================================
# Generate initial node ages
#
# Generates a feasible starting set of node ages for optimisation. Tip ages are
# fixed, whilst internal nodes are placed between their minimum permissible age
# and their effective upper age (the parent age and any uniform calibration
# maximum). The resulting ages satisfy topological and hard calibration bounds.
# ==============================================================================
initial_node_ages <- function(model,
                              alpha = 0.5) {
    if (alpha <= 0 || alpha >= 1) {
        stop("'alpha' must lie strictly between 0 and 1.")
    }

    node_ages <- numeric(model$n_tip + model$n_node)
    node_ages[seq_len(model$n_tip)] <- model$tip_ages

    ## Root: use an interior point when a hard upper bound applies; otherwise
    ## retain the existing one-unit offset above its minimum permissible age.
    root <- model$root
    root_min <- model$minimum_ages[root]
    root_upper <- node_upper_age(model, root)

    if (is.finite(root_upper)) {
        if (root_upper <= root_min) {
            stop("No feasible age interval for the root.")
        }
        node_ages[root] <- root_min + alpha * (root_upper - root_min)
    } else {
        node_ages[root] <- root_min + 1
    }

    ## Descendants are initialised inside the intersection of their parent's
    ## age and any uniform calibration maximum. Soft maxima are ignored here.
    if (model$n_node > 1) {
        for (i in 2:model$n_node) {
            node <- model$internal_nodes_preorder[i]
            parent <- model$parent_of[node]
            lower <- model$minimum_ages[node]
            upper <- node_upper_age(model, node, parent_age = node_ages[parent])

            if (!is.finite(upper) || upper <= lower) {
                stop("No feasible age interval for node ", node, ".")
            }

            node_ages[node] <- lower + alpha * (upper - lower)
        }
    }

    node_ages
}

# ==============================================================================
# Build optimisation state
#
# Constructs the complete optimisation state from a vector of optimisation
# parameters. The parameter vector is first transformed into node ages, from
# which branch durations, evolutionary rates and log-rates are calculated. The
# returned state contains all quantities required for likelihood evaluation.
# ==============================================================================

build_state <- function(theta, model) {
    ## Transform parameters to node ages

    node_ages <- theta_to_node_ages(theta, model)

    ## Branch durations

    parent_age <- node_ages[model$parent]
    child_age <- node_ages[model$child]

    durations <- parent_age - child_age

    ## Evolutionary rates

    rates <- model$changes / durations

    ## Log-rates

    log_rates <- log(rates)

    list(
        node_ages = node_ages,
        durations = durations,
        rates = rates,
        log_rates = log_rates
    )
}

# ==============================================================================
# Estimate lognormal rate parameters
#
# Estimates the mean and variance of log-rates by maximum likelihood. These
# parameters define the lognormal distribution of evolutionary rates used by
# the likelihood function.
# ==============================================================================
estimate_lognormal_parameters <- function(state, sigma_min = NULL) {
    log_rates <- state$log_rates

    mu <- mean(log_rates)
    sigma2_mle <- mean((log_rates - mu)^2)

    ## Constrained MLE under sigma >= sigma_min, if a floor was requested.
    sigma2 <- if (is.null(sigma_min)) {
        sigma2_mle
    } else {
        max(sigma2_mle, sigma_min^2)
    }

    list(
        mu = mu,
        sigma2_mle = sigma2_mle,
        sigma2 = sigma2,
        floor_active = !is.null(sigma_min) && sigma2_mle < sigma_min^2
    )
}

# ==============================================================================
# Log-likelihood under the lognormal rate model
#
# Computes the profile log-likelihood of the branch rates under a lognormal
# model. The mean and variance of the log-rates are estimated by maximum
# likelihood and substituted into the likelihood.
# ==============================================================================
logLik_lognormal_profile <- function(state, sigma_min = NULL) {
    pars <- estimate_lognormal_parameters(state, sigma_min = sigma_min)

    mu <- pars$mu
    sigma2 <- pars$sigma2
    log_rates <- state$log_rates
    n <- length(log_rates)

    ## Evaluate the normal log-likelihood at the unconstrained mean and the
    ## (possibly constrained) variance. Do not use the simplified profile
    ## formula when the variance floor is active.
    -0.5 * n * log(2 * pi * sigma2) -
        sum((log_rates - mu)^2) / (2 * sigma2)
}

# ==============================================================================
# Calibration log-likelihood
#
# Computes the contribution of node-age calibrations to the overall
# log-likelihood. Each calibration is evaluated independently according to its
# specified probability distribution. Nodes without calibrations contribute
# zero to the likelihood.
# ==============================================================================
logLik_calibrations <- function(state, model) {
    logLik <- 0

    for (node in model$internal_nodes_postorder) {
        calib <- model$calibrations[[node]]

        if (is.null(calib)) {
            next
        }

        age <- state$node_ages[node]

        logLik <- logLik + calibration_log_density(age, calib)
    }

    logLik
}

# ==============================================================================
# Calibration log-density
#
# Evaluates the log-density of a single calibration distribution.
# ==============================================================================
calibration_log_density <- function(age, calibration) {
    switch(calibration$distribution,
        exponential = {
            x <- age - calibration$age_min

            out <- rep(-Inf, length(x))

            keep <- x >= 0

            out[keep] <- dexp(
                x[keep],
                rate = calibration$rate,
                log = TRUE
            )

            out
        },
        gamma = {
            x <- age - calibration$age_min

            out <- rep(-Inf, length(x))

            keep <- x >= 0

            out[keep] <- dgamma(
                x[keep],
                shape = calibration$shape,
                rate = calibration$rate,
                log = TRUE
            )

            out
        },
        uniform = {
            dunif(
                age,
                min = calibration$age_min,
                max = calibration$age_max,
                log = TRUE
            )
        },
        stop(
            sprintf(
                "Unknown calibration distribution '%s'.",
                calibration$distribution
            )
        )
    )
}

# ==============================================================================
# Objective function
#
# Computes the negative log-likelihood for a vector of optimisation parameters.
# The parameter vector is transformed into a complete optimisation state, from
# which the profile log-likelihood of the branch rates and the contribution of
# any node-age calibrations are evaluated.
# ==============================================================================
infeasible_objective_value <- 1e10

objective <- function(theta, model) {
    ## Extreme theta values can collapse a parent age onto its lower bound
    ## (the logistic transform saturates), leaving a child with no feasible
    ## interval. Treat such points as very poor rather than aborting the fit.
    infeasible_value <- infeasible_objective_value

    if (length(theta) != model$n_node || any(!is.finite(theta))) {
        return(infeasible_value)
    }

    ## Build optimisation state

    state <- tryCatch(
        build_state(theta, model),
        treesurgeon_infeasible_ages = function(e) NULL
    )
    if (is.null(state) || any(!is.finite(state$log_rates))) {
        return(infeasible_value)
    }

    ## Evaluate log-likelihood

    logLik <-
        logLik_lognormal_profile(state, sigma_min = model$sigma_min) +
        logLik_calibrations(state, model)

    if (!is.finite(logLik)) {
        return(infeasible_value)
    }

    ## Optimisers minimise

    -logLik
}


#' Fit a maximum-likelihood time-scaling model
#'
#' Estimates divergence times under the specified rate model.
#'
#' @param model A \code{"timescale_ml"} object.
#' @param method Optimisation method passed to \code{\link[stats]{optim}}.
#' @param control A list of control arguments passed to \code{\link[stats]{optim}}.
#' @param n_starts Number of optimisation starts. The first uses the default
#'   initial node ages; additional starts are random.
#'
#' @return An object of class \code{"timescale_ml_fit"}. A warning is issued
#'   if the selected fit has a non-zero \code{\link[stats]{optim}} convergence
#'   code, which is stored in the \code{convergence} element.
#'
#' @export
fit_timescale_ml <- function(model,
                             method = "BFGS",
                             control = list(),
                             n_starts = 1L) {
    if (length(n_starts) != 1L || !is.finite(n_starts) ||
        n_starts < 1 || n_starts != as.integer(n_starts)) {
        stop("'n_starts' must be a single positive integer.")
    }
    n_starts <- as.integer(n_starts)

    ## Initial parameter values

    node_ages0 <- initial_node_ages(model)

    theta0 <- node_ages_to_theta(node_ages0, model)

    ## Optimisation from the default start and additional random starts.

    fits <- vector("list", n_starts)
    for (i in seq_len(n_starts)) {
        start <- if (i == 1L) theta0 else stats::rnorm(model$n_node)
        fits[[i]] <- optim(
            par = start,
            fn = objective,
            model = model,
            method = method,
            control = control
        )
    }

    values <- vapply(fits, function(x) x$value, numeric(1))
    valid <- which(is.finite(values) & values < infeasible_objective_value)
    if (length(valid) == 0L) {
        stop("All optimisation starts returned non-finite objective values.")
    }
    best_start <- valid[which.min(values[valid])]
    fit <- fits[[best_start]]

    ## Final state

    state <- build_state(fit$par, model)

    ## Time-scaled tree

    tree <- build_time_tree(state, model)

    ## Rate parameters

    pars <- estimate_lognormal_parameters(state, sigma_min = model$sigma_min)

    root <- model$root
    root_age <- state$node_ages[root]
    root_min <- model$minimum_ages[root]
    root_upper <- node_upper_age(model, root)
    root_uniform_max <- uniform_calibration_max_age(model, root)

    root_upper_active <- is_near_upper_bound(
        root_age, root_min, root_upper
    )

    root_max_active <- FALSE
    if (!is.null(model$root_max_age)) {
        root_max_active <- is_near_upper_bound(
            root_age, root_min, model$root_max_age
        )
    }

    root_uniform_max_active <- FALSE
    if (is.finite(root_uniform_max)) {
        root_uniform_max_active <- is_near_upper_bound(
            root_age, root_min, root_uniform_max
        )
    }

    root_upper_bound_source <- if (!is.finite(root_upper)) {
        "none"
    } else if (is.null(model$root_max_age)) {
        "uniform calibration"
    } else if (!is.finite(root_uniform_max) || model$root_max_age < root_uniform_max) {
        "root_max_age"
    } else if (root_uniform_max < model$root_max_age) {
        "uniform calibration"
    } else {
        "root_max_age and uniform calibration"
    }

    ## Record which uniformly calibrated nodes approach their hard upper bounds.
    uniform_max_active <- stats::setNames(
        rep(FALSE, length(model$internal_nodes_postorder)),
        as.character(model$internal_nodes_postorder)
    )
    for (node in model$internal_nodes_postorder) {
        uniform_max <- uniform_calibration_max_age(model, node)
        if (is.finite(uniform_max)) {
            uniform_max_active[as.character(node)] <- is_near_upper_bound(
                state$node_ages[node], model$minimum_ages[node], uniform_max
            )
        }
    }

    result <- list(
        model = model,
        tree = tree,
        node_ages = state$node_ages,
        durations = state$durations,
        rates = state$rates,
        theta = fit$par,
        mu = pars$mu,
        sigma2_mle = pars$sigma2_mle,
        sigma2 = pars$sigma2,
        sigma_min = model$sigma_min,
        sigma_floor_active = pars$floor_active,
        root_max_age = model$root_max_age,
        root_max_active = root_max_active,
        root_upper_bound = if (is.finite(root_upper)) root_upper else NULL,
        root_upper_bound_source = root_upper_bound_source,
        root_upper_active = root_upper_active,
        root_uniform_max_active = root_uniform_max_active,
        uniform_max_active = uniform_max_active,
        logLik = -fit$value,
        convergence = fit$convergence,
        counts = fit$counts,
        message = fit$message,
        n_starts = n_starts,
        best_start = best_start
    )
    result$tree$root.time <- root_age

    if (isTRUE(result$root_upper_active)) {
        warning(
            "The fitted root age is at or very near its hard upper bound (",
            root_upper_bound_source,
            "). The estimate is boundary-constrained and may be sensitive to this bound.",
            call. = FALSE
        )
    }

    if (!identical(as.integer(fit$convergence), 0L)) {
        warning(
            "The best optimisation start did not converge cleanly ",
            "(optim convergence code ", fit$convergence,
            if (!is.null(fit$message)) paste0(": ", fit$message) else "",
            "). Consider increasing 'control$maxit', using more 'n_starts', ",
            "or trying a different 'method'.",
            call. = FALSE
        )
    }

    if (isTRUE(result$sigma_floor_active)) {
        message(
            "The minimum log-rate SD constraint was active: the fitted node ages ",
            "are conditional on sigma_min = ", model$sigma_min, "."
        )
    }

    class(result) <- "timescale_ml_fit"

    result
}


# ==============================================================================
# Construct the maximum-likelihood time-scaled tree
#
# Replaces the original branch lengths (amounts of evolutionary change) with
# the inferred branch durations (time). The returned object is a standard
# "phylo" object and can therefore be used with existing functions in ape,
# phytools and related packages.
# ==============================================================================

build_time_tree <- function(state, model) {
    tree <- model$tree

    tree$edge.length <- state$durations

    tree
}

#' Align Extant Tips in a Phylogenetic Tree
#'
#' Identifies contemporaneous (extant) tips in a phylogenetic tree and
#' adjusts their terminal branch lengths so that all extant tips have
#' identical root-to-tip distances. This corrects small numerical
#' discrepancies in terminal branch lengths that can arise during
#' phylogenetic tree simulation or manipulation.
#'
#' Terminal branches belonging to extinct lineages are left unchanged,
#' preserving their original termination times. This is particularly
#' useful when analysing birth-death trees, where extinct lineages are
#' expected to terminate before the present, but extant lineages should
#' be contemporaneous.
#'
#' @param tree A phylogenetic tree of class `phylo`.
#' @param tol Numerical tolerance used to identify extant tips. Tips
#'   whose root-to-tip distances are within `tol` of the maximum
#'   root-to-tip distance are considered extant. The tolerance is
#'   expressed in the same units as the branch lengths.
#'
#' @return A modified phylogenetic tree of class `phylo`, with extant
#'   tips aligned to the maximum root-to-tip distance. Extinct terminal
#'   branches remain unchanged.
#'
#' @details
#' Small floating-point differences in root-to-tip distances can cause
#' contemporaneous tips to be interpreted as having different
#' termination times. In time-sliced analyses, this can result in
#' spurious extinction events at the final time slice.
#'
#' This function addresses this by extending the terminal branches of
#' extant tips by the difference between their root-to-tip distance and
#' the maximum root-to-tip distance. It does not extend genuinely
#' extinct lineages or otherwise modify the topology of the tree.
#'
#' The choice of `tol` is important: an excessively large tolerance
#' could cause recently extinct tips to be incorrectly identified as
#' extant.
#'
#' @examples
#' tree <- ape::pbtree(
#'     b = 0.2, d = 0.1, n = 50,
#'     extant.only = FALSE
#' )
#' tree <- align_extant_tips(tree)
#'
#' @export
align_extant_tips <- function(tree, tol = 1e-7) {
    tip_depths <- node.depth.edgelength(tree)[1:Ntip(tree)]
    max_depth <- max(tip_depths)

    extant <- (max_depth - tip_depths) < tol

    tip_edges <- which(tree$edge[, 2] <= Ntip(tree))
    tip_ids <- tree$edge[tip_edges, 2]
    extant_edges <- tip_edges[extant[tip_ids]]

    tree$edge.length[extant_edges] <-
        tree$edge.length[extant_edges] +
        (max_depth - tip_depths[tip_ids[extant[tip_ids]]])

    tree
}

#' Summarise Anagenesis, Extinction and Cladogenesis
#'
#' Summarises the decomposition of changes in mean trait value returned by
#' [sp_sorting()], using cumulative relative contributions, accumulated
#' absolute contributions and relative covariance contributions.
#'
#' @param res An object returned by [sp_sorting()].
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{cumulative}}{Cumulative relative contributions of
#'   anagenesis, extinction and cladogenesis to the overall net change
#'   in mean trait value.}
#'   \item{\code{net_change}}{Cumulative change associated with each
#'   component, expressed in the original trait units.}
#'   \item{\code{absolute_magnitude}}{Accumulated absolute interval-specific
#'   changes for each component, expressed in the original trait units.}
#'   \item{\code{absolute_relative}}{The proportion of total accumulated
#'   absolute change attributable to each component. Values are
#'   non-negative and sum to one when total accumulated magnitude is
#'   non-zero.}
#'   \item{\code{covariance}}{Relative covariance contributions of
#'   each component to variation in interval-specific changes in
#'   mean trait value.}
#'   \item{\code{timeslice}}{A data frame containing cumulative changes
#'   and cumulative relative contributions at each time slice.}
#' }
#'
#' @details
#' The function provides complementary summaries of the contributions of
#' anagenesis, extinction and cladogenesis to changes in mean trait value.
#' These measures describe different aspects of the decomposition and
#' should not be interpreted as interchangeable estimates of evolutionary
#' importance.
#'
#' The input must contain finite interval contributions, and time slices
#' must be ordered from the initial (root) time slice towards the tips.
#'
#' \strong{Cumulative relative contributions}
#'
#' The cumulative relative contribution of each component is calculated
#' as its cumulative change divided by the total net change:
#'
#' \deqn{
#' P_i = \frac{\sum_{j=1}^{m}\Delta x_{i,j}}
#' {\sum_{j=1}^{m}\Delta x_j}
#' }
#'
#' where \eqn{i} denotes anagenesis, extinction or cladogenesis, and
#' \eqn{m} is the number of intervals.
#'
#' These values describe the relative contribution of each process to
#' the overall net change between the initial and final time slices.
#' A positive value indicates that a component shifted the mean in the
#' same direction as the overall net change, whereas a negative value
#' indicates that it opposed the overall change. The sign of
#' \code{net_change} indicates whether the component increased or
#' decreased the mean trait value.
#'
#' Values may be negative or exceed one when components contribute in
#' opposing directions. The contributions sum to one, subject to
#' numerical precision, when the total net change is non-zero.
#' They are undefined when the overall net change is zero or
#' numerically indistinguishable from zero.
#'
#' \strong{Accumulated absolute contributions}
#'
#' Accumulated absolute contributions measure the sum of the absolute
#' interval-specific changes associated with each component,
#' irrespective of direction:
#'
#' \deqn{
#' A_i = \sum_{j=1}^{m}|\Delta x_{i,j}|
#' }
#'
#' Their relative contributions are calculated as:
#'
#' \deqn{
#' P_i^{abs} = \frac{A_i}{A_a + A_e + A_c}
#' }
#'
#' Unlike cumulative relative contributions, this measure does not
#' allow positive and negative interval-specific changes to cancel
#' one another. It can therefore distinguish components that produce
#' substantial changes in opposing directions from those producing
#' a sustained directional trend.
#'
#' These values describe accumulated absolute changes in the
#' mean-trait decomposition, not the total amount of trait evolution
#' across individual lineages. Opposing lineage-level changes may
#' already have cancelled within an interval.
#'
#' Accumulated absolute contributions can depend on the number and
#' spacing of time slices, and should therefore be compared between
#' analyses using consistent temporal resolutions.
#'
#' \strong{Relative covariance contributions}
#'
#' Relative covariance contributions describe the covariance between
#' variation in each component and variation in the observed
#' interval-specific changes in mean trait value:
#'
#' \deqn{
#' R_i = \frac{\operatorname{Cov}(\Delta x_i,\Delta x)}
#' {\operatorname{Var}(\Delta x)}
#' }
#'
#' These values describe the extent to which variation in each
#' component is associated with variation in the observed
#' interval-specific changes. They do not measure the proportion of
#' net evolutionary change attributable to a process, nor do they
#' establish a causal relationship.
#'
#' A component can make a substantial contribution to the overall
#' net change while having a relatively small covariance contribution
#' if its interval-specific contributions vary little through time.
#' Conversely, a component with a small net contribution can have a
#' large covariance contribution if its interval-specific changes
#' track fluctuations in the observed mean.
#'
#' Relative covariance contributions sum to one, subject to numerical
#' precision, when the components sum to the observed interval changes
#' and the variance of those changes is non-zero. Individual values
#' can be negative or exceed one when components covary in opposing
#' directions. The calculation requires at least two intervals and
#' non-negligible variation in the observed interval-specific changes.
#'
#' Covariance contributions can also depend on the number and spacing
#' of time slices.
#'
#' \strong{Cumulative time series}
#'
#' The \code{timeslice} data frame contains:
#' \describe{
#'   \item{\code{time}}{Time since the root of the tree.}
#'   \item{\code{cumulative_change}}{Cumulative observed change in
#'   mean trait value since the initial time slice.}
#'   \item{\code{cumulative_xa}}{Cumulative anagenetic change.}
#'   \item{\code{cumulative_xe}}{Cumulative extinction contribution.}
#'   \item{\code{cumulative_xc}}{Cumulative cladogenetic contribution.}
#'   \item{\code{relative_xa}}{Cumulative relative anagenetic
#'   contribution.}
#'   \item{\code{relative_xe}}{Cumulative relative extinction
#'   contribution.}
#'   \item{\code{relative_xc}}{Cumulative relative cladogenetic
#'   contribution.}
#' }
#'
#' The initial time slice has zero cumulative changes and undefined
#' relative contributions. Relative contributions can become large
#' or unstable when cumulative net change is close to zero.
#'
#' The three measures are descriptive summaries of the decomposition.
#' They do not, by themselves, provide statistical tests of whether
#' a process has a significant effect on trait evolution.
#'
#' @seealso [sp_sorting()], [anc_timeslice()]
#'
#' @export

sorting_summary <- function(res) {
    # --------------------------------------------------------
    # 1. Validate input
    # --------------------------------------------------------

    if (!is.list(res) || is.null(res$timeslice) ||
        !is.data.frame(res$timeslice)) {
        stop("res must contain a timeslice data frame from sp_sorting()")
    }

    required <- c(
        "time", "delta_x", "delta_xa", "delta_xe", "delta_xc",
        "xa", "xe", "xc", "x"
    )

    if (!all(required %in% names(res$timeslice))) {
        stop("res$timeslice is missing required columns")
    }

    d <- res$timeslice

    if (nrow(d) < 2) {
        stop("At least one interval is required")
    }

    if (any(!is.finite(d$time)) || any(diff(d$time) <= 0)) {
        stop("Time slices must be finite and strictly increasing")
    }

    # Remove initial slice, which has no interval contributions
    intervals <- d[-1, , drop = FALSE]

    components <- c(
        anagenesis = "delta_xa",
        extinction = "delta_xe",
        cladogenesis = "delta_xc"
    )

    delta_x <- intervals$delta_x

    delta_components <- intervals[
        , unname(components),
        drop = FALSE
    ]

    # Standardise component names
    names(delta_components) <- names(components)

    if (!is.numeric(delta_x) ||
        any(!is.finite(delta_x)) ||
        !all(vapply(delta_components, is.numeric, logical(1))) ||
        any(!is.finite(as.matrix(delta_components)))) {
        stop("Interval contributions must contain finite numeric values")
    }

    # --------------------------------------------------------
    # 2. Check additivity
    # --------------------------------------------------------

    component_row_sums <- rowSums(as.matrix(delta_components))

    additivity_error <- delta_x - component_row_sums

    additivity_scale <- pmax(
        1,
        abs(d$x[-1]),
        abs(d$x[-nrow(d)]),
        rowSums(abs(as.matrix(delta_components)))
    )

    additivity_tol <- sqrt(.Machine$double.eps) * additivity_scale

    if (any(abs(additivity_error) > additivity_tol)) {
        stop("Components do not sum to delta_x in every interval")
    }

    # --------------------------------------------------------
    # 3. Helper for safe division
    # --------------------------------------------------------

    safe_prop <- function(component, total, tol) {
        if (abs(total) <= tol) {
            return(NA_real_)
        }

        component / total
    }

    # --------------------------------------------------------
    # 4. Cumulative relative contributions
    # --------------------------------------------------------

    cum_x <- cumsum(delta_x)

    cum_components <- colSums(delta_components)

    cumulative_scale <- sum(abs(as.matrix(delta_components)))

    cumulative_tol <- sqrt(.Machine$double.eps) *
        max(cumulative_scale, .Machine$double.xmin)

    cumulative <- vapply(
        cum_components,
        safe_prop,
        numeric(1),
        total = tail(cum_x, 1),
        tol = cumulative_tol
    )

    # --------------------------------------------------------
    # 5. Net change in trait units
    # --------------------------------------------------------

    net_change <- cum_components

    # --------------------------------------------------------
    # 6. Accumulated absolute contributions
    # --------------------------------------------------------

    absolute_magnitude <- colSums(abs(as.matrix(delta_components)))

    abs_total <- sum(absolute_magnitude)

    abs_tol <- sqrt(.Machine$double.eps) *
        max(abs_total, .Machine$double.xmin)

    absolute_relative <- vapply(
        absolute_magnitude,
        safe_prop,
        numeric(1),
        total = abs_total,
        tol = abs_tol
    )

    # --------------------------------------------------------
    # 7. Relative covariance contributions
    # --------------------------------------------------------

    covariance <- setNames(
        rep(NA_real_, length(components)),
        names(components)
    )

    delta_scale <- max(
        abs(delta_x),
        .Machine$double.xmin
    )

    covariance_tol <- sqrt(.Machine$double.eps) * delta_scale

    if (length(delta_x) >= 2 &&
        sd(delta_x) > covariance_tol) {
        covariance <- vapply(
            delta_components,
            function(z) {
                cov(z, delta_x) / var(delta_x)
            },
            numeric(1)
        )

        names(covariance) <- names(components)
    }

    # --------------------------------------------------------
    # 8. Cumulative time series
    # --------------------------------------------------------

    cumulative_change <- c(0, cum_x)

    cumulative_xa <- c(0, cumsum(delta_components$anagenesis))
    cumulative_xe <- c(0, cumsum(delta_components$extinction))
    cumulative_xc <- c(0, cumsum(delta_components$cladogenesis))

    timeslice <- data.frame(
        time = d$time,
        cumulative_change = cumulative_change,
        cumulative_xa = cumulative_xa,
        cumulative_xe = cumulative_xe,
        cumulative_xc = cumulative_xc
    )

    # Calculate a separate tolerance for each cumulative time slice
    cumulative_slice_scale <- (
        abs(cumulative_xa) +
            abs(cumulative_xe) +
            abs(cumulative_xc)
    )

    cumulative_slice_tol <- sqrt(.Machine$double.eps) *
        pmax(cumulative_slice_scale, .Machine$double.xmin)

    timeslice$relative_xa <- mapply(
        safe_prop,
        cumulative_xa,
        cumulative_change,
        cumulative_slice_tol
    )

    timeslice$relative_xe <- mapply(
        safe_prop,
        cumulative_xe,
        cumulative_change,
        cumulative_slice_tol
    )

    timeslice$relative_xc <- mapply(
        safe_prop,
        cumulative_xc,
        cumulative_change,
        cumulative_slice_tol
    )

    # --------------------------------------------------------
    # 9. Cross-check against sp_sorting() cumulative output
    # --------------------------------------------------------

    reconstructed_mean <- d$x[1] + cumulative_change

    # Check cumulative component changes against sp_sorting()
    expected_xa <- d$xa - d$xa[1]
    expected_xe <- d$xe - d$xe[1]
    expected_xc <- d$xc - d$xc[1]

    expected_components <- cbind(
        anagenesis = expected_xa,
        extinction = expected_xe,
        cladogenesis = expected_xc
    )

    calculated_components <- cbind(
        anagenesis = cumulative_xa,
        extinction = cumulative_xe,
        cladogenesis = cumulative_xc
    )

    component_check_scale <- pmax(
        rowSums(abs(expected_components)),
        rowSums(abs(calculated_components)),
        .Machine$double.xmin
    )

    component_check_tol <- sqrt(.Machine$double.eps) *
        component_check_scale

    if (any(
        abs(expected_components - calculated_components) >
            component_check_tol
    )) {
        stop("Cumulative components do not match sp_sorting() output")
    }

    # Check reconstructed mean against observed mean
    mean_check_scale <- pmax(
        abs(d$x),
        abs(reconstructed_mean),
        cumulative_slice_scale,
        .Machine$double.xmin
    )

    mean_check_tol <- sqrt(.Machine$double.eps) * mean_check_scale

    if (any(
        !is.finite(d$x) |
            abs(reconstructed_mean - d$x) > mean_check_tol
    )) {
        stop("Cumulative components do not reconstruct the observed mean")
    }

    # --------------------------------------------------------
    # 10. Return results
    # --------------------------------------------------------

    return(list(
        cumulative = cumulative,
        net_change = net_change,
        absolute_magnitude = absolute_magnitude,
        absolute_relative = absolute_relative,
        covariance = covariance,
        timeslice = timeslice
    ))
}
