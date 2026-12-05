/**
* The reference Fortran sources: one version, one place (ticket 0137).
*
* `data/reference.json` names the LAPACK release every translation, fixture
* and check takes as its reference. Its tree (bin/fetch-reference.sh) holds
* LAPACK under SRC/ and INSTALL/ and the reference BLAS under BLAS/SRC/, so
* BLAS and LAPACK come from the same release. Python reads the same file
* through bin/reference.py, shell scripts through `node -p`.
*/

'use strict';

var path = require( 'path' );
var REF = require( './../../data/reference.json' );

var ROOT = path.resolve( __dirname, '..', '..' );
var VERSION = REF.lapack;
var LAPACK_REL = path.join( 'data', 'lapack-' + VERSION );

module.exports = {
	'ROOT': ROOT,
	'VERSION': VERSION,

	// Repository-relative paths (the form tracked data files record).
	'LAPACK_REL': LAPACK_REL,
	'SRC_REL': path.join( LAPACK_REL, 'SRC' ),
	'INSTALL_REL': path.join( LAPACK_REL, 'INSTALL' ),
	'BLAS_REL': path.join( LAPACK_REL, 'BLAS', 'SRC' ),

	// Absolute paths.
	'LAPACK_DIR': path.join( ROOT, LAPACK_REL ),
	'SRC': path.join( ROOT, LAPACK_REL, 'SRC' ),
	'INSTALL': path.join( ROOT, LAPACK_REL, 'INSTALL' ),
	'BLAS': path.join( ROOT, LAPACK_REL, 'BLAS', 'SRC' ),

	// The upstream tree on GitHub, at this release's tag.
	'UPSTREAM': 'https://github.com/Reference-LAPACK/lapack/blob/v' + VERSION + '/'
};
