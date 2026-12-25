### =========================================================================
### realize()
### -------------------------------------------------------------------------
###


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Internal helper to support block by block realization
###
### Used by coercion to RleArray, HDF5Array::writeHDF5Array(),
### HDF5Array::writeTENxMatrix(), ZarrArray::writeZarrArray(),
### and ZarrArray::writeZarrSparseMatrix().
###

BLOCK_write_to_sink <- function(sink, x, block.shape="first-dim-grows-first",
                                verbose=NA)
{
    stopifnot(identical(dim(sink), dim(x)))
    ## --- REVISIT THIS ---
    ## 'sink' and 'x' might both have underlying physical chunks. For now
    ## we choose to use a grid that is compatible with the physical chunks
    ## of 'sink'. Calling 'defaultSinkAutoGrid()' on 'sink' generates such
    ## grid.
    ## TODO: Note that it might be beneficial to use a grid that is **also**
    ## compatible with the physical chunks of 'x' when possible, so we might
    ## want to add that kind of capability to 'defaultSinkAutoGrid()'.
    grid <- defaultSinkAutoGrid(sink, block.shape=block.shape)
    verbose <- normarg_verbose(verbose)

    FUN <- function(sink, viewport, x, verbose, verbose_read_block)
    {
        effective_grid <- effectiveGrid()
        current_block_id <- currentBlockId()
        if (verbose) {
            x_is_sparse <- is_sparse(x)
            nblock <- length(effective_grid)
            block <- verbose_read_block(x, viewport, x_is_sparse,
                                        as.sparse=NA, current_block_id, nblock)
        } else {
            block <- read_block(x, viewport, as.sparse=NA)
        }
        ## 'block' is either an ordinary array or SparseArray derivative
        ## (SVT_SparseArray or COO_SparseArray object).
        if (verbose)
            message("\\ Writing it ... ", appendLF=FALSE)
        sink <- write_block(sink, viewport, block)
        if (verbose)
            message("OK")
        sink
    }
    sinkApply(sink, FUN, x, verbose, verbose_read_block,
              grid=grid, verbose=FALSE)
}


### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### realize()
###

setGeneric("realize", function(x, ...) standardGeneric("realize"))

### Realize an array-like object in memory if 'BACKEND' is NULL, otherwise
### on disk.
### Note that, when 'BACKEND' is not NULL, 'x' gets realized as a "pristine"
### DelayedArray object (e.g. an HDF5Array object), that is, as a DelayedArray
### object that carries no delayed operations. This means that if 'x' is a
### DelayedArray object, the returned object is another DelayedArray object
### that is semantically equivalent to 'x' but where the delayed operations
### carried by 'x' have been realized.
### Will raise an error if 'x' is not an array-like object. Non array-like
### objects (e.g. SummarizedExperiment objects) need to have their own
### realize() method.
setMethod("realize", "ANY",
    function(x, BACKEND=getAutoRealizationBackend())
    {
        if (is.null(dim(x)))
            stop(wmsg("realization of ", class(x)[[1L]], " objects ",
                      "is not supported"))
        if (!is.null(BACKEND)) {
            load_BACKEND_package(BACKEND)
            return(as(x, BACKEND))
        }
        if (is_sparse(x)) {
            as(x, "SVT_SparseArray")
        } else {
            ## When 'BACKEND' is NULL, realize() will act as a no-op on an
            ## ordinary matrix or array.
            as.array(x)
        }
    }
)

