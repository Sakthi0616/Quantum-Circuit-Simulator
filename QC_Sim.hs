import Data.Complex
import Numeric.LinearAlgebra
import System.IO
import Control.Monad (forM)

type QubitState = Vector (Complex Double)
type QuantumGate = Matrix (Complex Double)

-- Basic 2x2 Single-Qubit Gates
pauliX, pauliY, pauliZ, hadamard :: QuantumGate
pauliX = (2><2) [0,1,1,0] :: QuantumGate
pauliY = (2><2) [0, -i, i, 0] :: QuantumGate where i = 0 :+ 1
pauliZ = (2><2) [1,0,0,-1] :: QuantumGate
hadamard = scale (1 / sqrt 2) $ (2><2) [1,1,1,-1] :: QuantumGate

-- Two-Qubit and Three-Qubit Gates
cnot :: QuantumGate
cnot = (4><4) [1,0,0,0,
               0,1,0,0,
               0,0,0,1,
               0,0,1,0] :: QuantumGate

swapGate :: QuantumGate
swapGate = (4><4) [1,0,0,0,
                   0,0,1,0,
                   0,1,0,0,
                   0,0,0,1] :: QuantumGate

toffoli :: QuantumGate
toffoli = (8><8)
  [1,0,0,0,0,0,0,0,
   0,1,0,0,0,0,0,0,
   0,0,1,0,0,0,0,0,
   0,0,0,1,0,0,0,0,
   0,0,0,0,1,0,0,0,
   0,0,0,0,0,1,0,0,
   0,0,0,0,0,0,0,1,
   0,0,0,0,0,0,1,0] :: QuantumGate

-- Identity Matrix 2x2
identity2 :: QuantumGate
identity2 = ident 2

kroneckerProduct :: QuantumGate -> QuantumGate -> QuantumGate
kroneckerProduct = kronecker

-- Apply a single-qubit gate to the specified qubit (0-based indexing from right)
applyGateToQubit :: Int -> Int -> QuantumGate -> QuantumGate
applyGateToQubit totalQubits target gate =
  let leftCount = totalQubits - target - 1
      rightCount = target
      left = if leftCount == 0 then (1 >< 1) [1] else foldl1 kroneckerProduct (replicate leftCount identity2)
      right = if rightCount == 0 then (1 >< 1) [1] else foldl1 kroneckerProduct (replicate rightCount identity2)
  in left `kroneckerProduct` gate `kroneckerProduct` right

-- Multi-qubit gate insertion: currently only supports for 2 or 3 qubits, full gate acts on whole system
-- For simplicity, apply multi-qubit gates only if target qubits are at specific positions (rightmost)
applyMultiQubitGate :: Int -> [Int] -> QuantumGate -> QuantumGate
applyMultiQubitGate totalQubits targets gate =
  -- targets must be consecutive qubits at the rightmost positions, e.g. last 2 or 3 qubits
  -- else error, for full correctness this needs to be generalized
  let expectedTargets = [totalQubits - length targets .. totalQubits - 1]
  in if targets == expectedTargets
     then gate `kroneckerProduct` (ident (2^(totalQubits - length targets)))
     else error "Multi-qubit gates must target the rightmost consecutive qubits currently."

-- Initialize |0>^n state
initializeState :: Int -> QubitState
initializeState n = assoc (2^n) 1 [(0, 1 :+ 0)]

-- Apply gates to state vector
applyCircuit :: Int -> [(Either Int [Int], String)] -> QubitState
applyCircuit n gates =
  let initialState = initializeState n
      gateMapSingle = [("X", pauliX), ("Y", pauliY), ("Z", pauliZ), ("H", hadamard)]
      gateMapMulti = [("CNOT", cnot), ("TOFFOLI", toffoli)]
      
      applyGate (Left idx, name) state =
        case lookup name gateMapSingle of
          Just g -> applyGateToQubit n idx g #> state
          Nothing -> state  -- skip unknown single-qubit gates gracefully
          
      applyGate (Right idxs, name) state =
        case lookup name gateMapMulti of
          Just g -> applyMultQGate idxs g #> state
          Nothing -> state -- skip unknown multi-qubit gates gracefully
      
      applyMultQGate targets g =
        -- support only when targets are last qubits as per applyMultiQubitGate
        applyMultiQubitGate n targets g
      
  in foldl (flip applyGate) initialState gates

-- Partial trace helper: trace out last qubits (for simplicity)
partialTrace :: Int -> QubitState -> Matrix (Complex Double)
partialTrace n state =
  -- We treat n qubits, split in half: trace out second half
  let d = 2^(n `div` 2)
      reshaped = reshape d state -- reshape vector (2^n) into matrix (d x (2^(n - n/2)))
      rho = reshaped `mul` (ctrans reshaped) -- full density matrix
      -- Partial trace: sum over "traced out" subsystem indices
      -- Here we trace out the second subsystem by summing over blocks
      -- rho is size d x d, we get reduced density matrix of size d x d by tracing out other half
  in rho -- simplification; real partial trace needs more work

-- Compute purity Tr(ρ^2) as entanglement measure
computePurity :: Matrix (Complex Double) -> Double
computePurity rho = 
  let rhoSquared = rho <> rho
      traced = trace rhoSquared
  in realPart traced

-- Improved entanglement check
isEntangled :: Int -> QubitState -> Bool
isEntangled n state
  | n <= 1 = False
  | otherwise =
    let d = 2^(n `div` 2)
        reshaped = reshape d state
        rho = reshaped `mul` (ctrans reshaped) -- pure state density matrix for half subsystem
        purity = computePurity rho
    in purity < 1.0 - 1e-10 -- with a tolerance

-- Parsing gates with multi-qubit support
parseGate :: String -> Either (Either Int [Int], String) String
parseGate s =
  let ws = words s
  in case ws of
       [idxStr, name] ->
         case reads idxStr :: [(Int,String)] of
           [(idx, "")] -> Left (Left idx, map toUpperStr name)
           _ -> error "Invalid gate input"
       (idxStrs) ->
         -- multi-qubit gate format: e.g. "0 1 CNOT" or "0 1 2 TOFFOLI"
         let (idxParts, gateParts) = span (all (`elem` ['0'..'9'])) (words s)
             idxs = map read idxParts
             gname = unwords gateParts
         in if null gateParts
              then error "Invalid multi-qubit gate input"
              else Left (Right idxs, map toUpperStr gname)

toUpperStr :: String -> String
toUpperStr = map (\c -> if 'a' <= c && c <= 'z' then toEnum (fromEnum c - 32) else c)

-- Main IO
main :: IO ()
main = do
  putStrLn "Enter number of qubits:"
  hFlush stdout
  numQubitsStr <- getLine
  let numQubits = read numQubitsStr :: Int

  putStrLn "Enter number of gates:"
  hFlush stdout
  numGatesStr <- getLine
  let numGates = read numGatesStr :: Int

  putStrLn "Enter the gates line by line:"
  putStrLn "Single-qubit gates format: '<index> <gate>' (e.g., '1 H')"
  putStrLn "Multi-qubit gates format: '<index1> <index2> <gate>' (e.g., '0 1 CNOT')"

  circuitLines <- forM [1..numGates] $ \_ -> getLine
  let parsedGates = map (either (error "Failed to parse gates") id . Right . parseGate) circuitLines
      -- parsedGates :: [(Either Int [Int], String)]

  let finalState = applyCircuit numQubits parsedGates

  putStrLn "\nFinal Quantum State:"
  print finalState

  if isEntangled numQubits finalState
    then putStrLn "The system is entangled."
    else putStrLn "The system is not entangled."

