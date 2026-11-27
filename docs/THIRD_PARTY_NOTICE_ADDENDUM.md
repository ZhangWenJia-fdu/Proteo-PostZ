# ProteoPostZ V2.2.1 supplemental third-party notices

This addendum accompanies the V2.2.1 source and Windows distribution materials.
The original copyright, license, and warranty notices continue to apply.

## uwot 0.2.4 and dqrng 0.4.1

The Windows uwot library uses source from the dqrng header
`inst/include/convert_seed.h`, Copyright 2019 Aaron Lun, under the GNU
Affero General Public License version 3. The dqrng PCG headers carry
their Apache-2.0 or MIT notices. Its xoshiro header carries the CC0 notice.
The original `dqrng/LICENSE.note` specifies these file-level terms.
The uwot source retains its original GPL version 3-or-later terms.

The main V2.2.1 source attachment contains the complete uwot and dqrng
package archives, including `src/Makevars`, and the AGPLv3 and GPLv3
texts. It also contains the matching Rcpp, RcppAnnoy, and RcppProgress source
packages. It also contains BH and sitmo for dqrng. Use the normal R package build and install commands with the
package versions specified by the V2.2.1 inventory. Preserve the original
notices and make the matching source set available alongside the binary.

## Rtsne 0.17

The complete file-scoped BSD terms are in `portable/Rlibs/Rtsne/LICENSE`
and the [copy provided here](licenses/Rtsne-0.17-LICENSE.txt).
Copy the following acknowledgement to release announcements, download
descriptions, or other advertising that mentions t-SNE features using Rtsne.

> This product includes software developed by the Delft University of Technology.

## Generated R package path metadata

The V2.2.1 Windows distribution uses relative paths in selected generated R
help indexes, help source references, and package namespace build-path records.
These packaging modifications were made on 2026-11-27 for BiocGenerics 0.54.1,
GenomeInfoDb 1.44.3, GenomeInfoDbData 1.2.14, HSMMSingleCell 1.28.0,
lintr 3.3.0-1, Rdpack 2.6.4, selectr 0.5-0, slingshot 2.16.0,
SQUAREM 2026.1, and tinytex 0.58. Help content, line references, alias entries,
package code, package versions, and upstream copyright and license notices
are preserved. The [source availability guide](SOURCE_AVAILABILITY.md) points
to the corresponding source materials and generation notes.

## Browser resources

- **bootstrap-datepicker 1.10.0** is distributed under the
  [Apache License 2.0](licenses/bootstrap-datepicker-1.10.0-LICENSE.txt).
  Shiny 1.14.0 supplies an adapted copy under `www/shared/datepicker/`.
  Its JavaScript uses a first-body container selector. Its CSS and SCSS
  are adapted for Shiny and Bootstrap theming. The ProteoPostZ Windows distribution marks these Shiny adaptations in all five
  affected JS, CSS and SCSS files. The source attachment includes the notice patch.
- **DataTables extensions** retain their SpryMedia copyright banners.
  Version-specific MIT license texts are in [licenses/datatables/](licenses/datatables/).
  Buttons 2.4.2 embeds FileSaver.js 1.3.3 in `buttons.html5.min.js`. Preserve Eli Grey's notice and the
  [FileSaver MIT license](licenses/FileSaver-1.3.3-LICENSE.txt).
- **Buttons export assets** also include [JSZip 3.10.1](licenses/jszip-3.10.1-LICENSE.txt)
  (MIT option) with [Pako 1.0.5](licenses/pako-1.0.5-LICENSE.txt), and
  [pdfmake 0.2.7](licenses/pdfmake-0.2.7-LICENSE.txt) under MIT.
  The four [Roboto 3.005 fonts](licenses/Roboto-3.005-embedded-metadata.txt)
  in `vfs_fonts.js` retain Google's copyright and the
  [Apache License 2.0](licenses/Apache-2.0.txt).
- **Glyphicons Halflings 1.009**, Copyright 2014 Jan Kovarik, is bundled
  as part of Bootstrap 3. Acknowledgement goes to [Glyphicons](https://glyphicons.com/).
  [Bootstrap 3 components documentation](https://getbootstrap.com/docs/3.4/components/#glyphicons).
- **Open Sans 1.10** in rmarkdown's ioslides 13.5.1 is distributed under the
  [Apache License 2.0](licenses/Apache-2.0.txt). The fonts' metadata identifies
  Google Corporation and Ascender Corporation, with digitized-data copyright
  dates of 2010–2011 or 2011 depending on the face. The newer Open Sans 3.003
  webfonts in bslib carry their own SIL OFL 1.1 terms.
- **Source Code Pro** used by ioslides carries the full SIL OFL 1.1 and the
  Adobe notice in the font metadata. For bslib 0.9.0 webfonts, retain the
  recorded attributions and the matching license text. Source Sans Pro
  1.095 / 2.045 carries Adobe Systems Incorporated's 2010–2018 notice.
  Source Code Pro 1.016 / 1.018 carries Adobe Systems Incorporated's
  2010–2020 notice. The reserved name is “Source” for both. Lato 1.104
  carries the 2010–2011 tyPoland Lukasz Dziedzic notice and the reserved
  name “Lato”. Ubuntu 0.83
  carries Canonical Ltd.'s 2011 notice and uses the Ubuntu Font Licence 1.0.
  See [font metadata](licenses/FONT_METADATA.txt) and the OFL and UFL texts in the
  [archived license directory](licenses/upstream-font-references/).

## Compiled libraries and embedded data

- The GNU libiconv, libidn2, libunistring, libintl, libgcrypt and libgpg-error
  libraries retain the GNU terms stated by their respective source
  distributions. The R Windows notice selects LGPL 2.1 for Cairo.
  For a static combination distributed under LGPL terms, preserve the
  recipient's rights to modify the covered library, relink it, and reverse
  engineer for debugging those modifications. Make the applicable libraries'
  source and the required relink materials available alongside the binary.
- The Public Suffix List used by libpsl is available in Source Code Form at
  `list/public_suffix_list.dat` in `native-sources/libpsl-0.21.5.tar.gz` in the [versioned source attachment](SOURCE_AVAILABILITY.md)
  under the [Mozilla Public License 2.0](licenses/MPL-2.0.txt). The list's SHA1
  matches the value in the bundled R `internet.dll`.
