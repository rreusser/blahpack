	if ( ref ) {
		// Restore the first block's input and solve in the reference order:
		copyBlock( false, MM, w0, Bv, eb1, eb2, ob, SAVE );
		referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
	}
	return B;
}


// EXPORTS //

export default ztrsm;
