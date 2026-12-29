import MalikEph

let tt = MalikJd(high: 2451545, low: 0)
var hip: UInt32 = 0
var offset = 0.0
let lookup = malik_eph_star_hip("Regulus", &hip, nil, 0)
let status = malik_eph_mean_ayanamsa_tt(Int32(MALIK_AYA_LAHIRI), tt, &offset, nil, 0)
guard lookup == MALIK_OK, status == MALIK_OK else {
    fatalError("MalikEph error (lookup \(lookup), offset \(status))")
}
print("Regulus HIP \(hip), Lahiri \(offset)°")
