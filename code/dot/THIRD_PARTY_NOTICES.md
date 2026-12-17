# Third-party notices

Install [NIRFAST 9.1](https://github.com/nirfast-admin/NIRFAST) separately. The following three files
implement or adapt parts of the NIRFAST methods. The [NIRFAST license](https://github.com/nirfast-admin/NIRFAST/blob/master/LICENSE)
is reproduced below.

- `jacobian/jacobian_stnd_cw_persource.m`: the FEM system, source vectors and forward / adjoint field solves follow NIRFAST
  `jacobian_stnd.m` (3D, CW); the element coefficients are probed from the NIRFAST mex function `IntFG_tet4`.
- `forward/s2g_forward_variant.m`: the adjoint field solve (`adjoint_negfrac`) follows the same NIRFAST code.
- `forward/s2f_move_rule.m`: an implementation of the rule of NIRFAST `move_source.m` (3D, tetrahedral branch).

NIRFAST is distributed under the following licence (text of the NIRFAST section of its LICENSE file):

```
Copyright (c) 2003, Dartmouth College NIRFAST Group
All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
    * Neither the name of the Dartmouth College nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.


THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```
