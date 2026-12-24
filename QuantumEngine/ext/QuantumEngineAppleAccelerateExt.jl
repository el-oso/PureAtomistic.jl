# AppleAccelerate forwards the BLAS and LAPACK calls of the process to Accelerate itself when it is loaded. This module holds no
# code: that it is loaded tells `SCF` so.
module QuantumEngineAppleAccelerateExt

using AppleAccelerate: AppleAccelerate
using QuantumEngine: QuantumEngine

end
