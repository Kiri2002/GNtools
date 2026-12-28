// PlantCARE element classifications bundled with TBtools.

pub(crate) fn classify_plantcare(description: &str) -> Option<(&'static str, &'static str)> {
    match description {
        "\"cis-acting element associated to ABRE, involved in ABA responsiveness" => {
            Some(("Phytohormone", "ABA"))
        }
        "\"cis-acting element involved in dehydration, low-temp, salt stresses" => {
            Some(("Environment", "Mixed stress"))
        }
        "\"element involved in UV-light, fungal elicitor and wounding responses" => {
            Some(("Environment", "Mixed stress"))
        }
        "\"element involved in auxin, salicylic acid and oxidative stresses" => {
            Some(("Phytohormone", "Mixed Phytohormone"))
        }
        "\"involved in response to auxin, salicylic acid and methyl jasmonate" => {
            Some(("Phytohormone", "Mixed Phytohormone"))
        }
        "\"involved in zein storage protein regulation, endosperm formation" => {
            Some(("Tissue", "Endosperm"))
        }
        "60K protein binding site" => Some(("Common", "Common")),
        "CG-1 factor binding site" => Some(("Environment", "UV-irradiation")),
        "CG-1 factor binding site (binding activity induced by UV-irradiation)" => {
            Some(("Environment", "UV-irradiation"))
        }
        "Function of site" => Some(("Common", "Common")),
        "GBF3 factor binding site" => Some(("Common", "Common")),
        "GT-1 factor binding site" => Some(("Common", "Common")),
        "MYB Binding Site" => Some(("TF", "MYB Binding Site")),
        "MYB binding site involved in drought-inducibility" => Some(("TF", "MYB Binding Site")),
        "MYB binding site involved in light responsiveness" => Some(("TF", "MYB Binding Site")),
        "MYBHv1 binding site" => Some(("TF", "MYB Binding Site")),
        "MeJA-responsive element" => Some(("Phytohormone", "MeJA")),
        "SEF1 factor binding site" => Some(("TF", "SEF1")),
        "SEF3 factor binding site" => Some(("TF", "SEF3")),
        "SEF4 factor binding site" => Some(("TF", "SEF4")),
        "TEF 1 factor binding site" => Some(("TF", "TEF")),
        "auxin-responsive element" => Some(("Phytohormone", "Auxin")),
        "binding site of AT-rich DNA binding protein (ATBP-1)" => Some(("Common", "Common")),
        "cis-acting element conferring high transcription levels" => Some(("Common", "Common")),
        "cis-acting element involved in ABA and VP1 responsiveness" => {
            Some(("Phytohormone", "ABA"))
        }
        "cis-acting element involved in cell cycle regulation" => Some(("Stage", "Cell Cycle")),
        "cis-acting element involved in defense and stress responsiveness" => {
            Some(("Environment", "Mixed stress"))
        }
        "cis-acting element involved in gibberellin-responsiveness" => {
            Some(("Phytohormone", "gibberellin"))
        }
        "cis-acting element involved in low-temperature responsiveness" => {
            Some(("Environment", "Low-temperature"))
        }
        "cis-acting element involved in phytochrome down-regulation expression" => {
            Some(("Common", "Common"))
        }
        "cis-acting element involved in the basal expression of the PR1 genes" => {
            Some(("Common", "Common"))
        }
        "cis-acting regulatory element associated to the TGAGTCA motif" => {
            Some(("Common", "Common"))
        }
        "cis-acting regulatory element associated with GCN4" => Some(("Common", "Common")),
        "cis-acting regulatory element essential for the anaerobic induction" => {
            Some(("Environment", "Anaerobic"))
        }
        "cis-acting regulatory element involved in auxin responsiveness" => {
            Some(("Phytohormone", "Auxin"))
        }
        "cis-acting regulatory element involved in circadian control" => {
            Some(("Stage", "Circadian"))
        }
        "cis-acting regulatory element involved in endosperm regulation" => {
            Some(("Tissue", "Endosperm"))
        }
        "cis-acting regulatory element involved in seed-specific regulation" => {
            Some(("Tissue", "Seed"))
        }
        "cis-acting regulatory element involved in the root-specific expression" => {
            Some(("Tissue", "Root"))
        }
        "cis-acting regulatory element involved in zein metabolism regulation" => {
            Some(("Phytohormone", "Zein"))
        }
        "cis-acting regulatory element related to meristem expression" => {
            Some(("Tissue", "Meristem"))
        }
        "cis-acting regulatory element required for endosperm expression" => {
            Some(("Tissue", "Endosperm"))
        }
        "cis-acting regulatory element root specific" => Some(("Tissue", "Root")),
        "cis-element required for elicitor-mediated gene activation" => {
            Some(("Environment", "Elicitor"))
        }
        "cis-regulatory element involved in endosperm expression" => Some(("Tissue", "Endosperm")),
        "element conferring higher activity in dark-grown" => Some(("Environment", "Dark")),
        "element for maximal elicitor-mediated activation (2copies)" => {
            Some(("Environment", "Elicitor"))
        }
        "element involved in differentiation of the palisade mesophyll cells" => {
            Some(("Tissue", "Palisade mesophyll cells"))
        }
        "element involved in the control of leaf morphology development" => {
            Some(("Tissue", "Leaf"))
        }
        "enhancer-like element involved in anoxic specific inducibility" => {
            Some(("Environment", "Anoxic"))
        }
        "involved in endosperm-specific negative expression" => Some(("Tissue", "Endosperm")),
        "involved in shoot-specific expression and light responsiveness" => {
            Some(("Environment", "Light"))
        }
        "jasmonate and elicitor-responsive element" => Some(("Phytohormone", "Jasmonate")),
        "light responsive element containing I-box and G-box" => Some(("Common", "Common")),
        "part of a conserved DNA module array (CMA3)" => Some(("Common", "Common")),
        "part of a conserved DNA module array in a rbcS gene (CMA3)" => Some(("Common", "Common")),
        "part of a conserved DNA module involved with light responsiveness" => {
            Some(("Environment", "Light"))
        }
        "part of a light response element" => Some(("Environment", "Light")),
        "part of a light responsive module" => Some(("Environment", "Light")),
        "part of a module for light response" => Some(("Environment", "Light")),
        "regulatory element involved in cold- and dehydration-responsiveness" => {
            Some(("Environment", "Dehydration"))
        }
        "repressing element" => Some(("Common", "Common")),
        "responsive element to auxin-free medium" => Some(("Phytohormone", "Auxin")),
        "sequence conserved in alpha-amylase promoters" => Some(("Common", "Common")),
        "short_function" => Some(("Common", "Common")),
        "single-strand DNA-binding proteins site (ssDBP-1 and -2)" => Some(("Common", "Common")),
        "transactivator in the cell cycle-dependent transcription" => Some(("Stage", "Cell Cycle")),
        "transactivator in the cell-cycle dependent transcription" => Some(("Stage", "Cell Cycle")),
        "wound-responsive element" => Some(("Environment", "Wound")),
        "HBP factor binding site" => Some(("TF", "HBP Binding Site")),
        "MYB binding site involved in flavonoid biosynthetic genes regulation" => {
            Some(("TF", "MYB Binding Site"))
        }
        "abscisic acid responsive element" => Some(("Phytohormone", "ABA")),
        "cis-acting element involved in light responsiveness" => Some(("Environment", "Light")),
        "cis-acting regulatory element involved in the MeJA-responsiveness" => {
            Some(("Environment", "MeJA"))
        }
        "elicitor-responsive element" => Some(("Environment", "Elicitor")),
        "ethylene-responsive element" => Some(("Phytohormone", "Ethylene")),
        "gibberellin-responsive element and part of a light responsive element" => {
            Some(("Phytohormone", "Gibberellin"))
        }
        "nodule specific factor binding site" => Some(("Tissue", "Nodule")),
        "part of an auxin-responsive element" => Some(("Phytohormone", "Auxin")),
        "cis-acting element involved in heat stress responsiveness" => {
            Some(("Environment", "Heat"))
        }
        "cis-acting element involved in salicylic acid responsiveness" => {
            Some(("Phytohormone", "Salicylic acid"))
        }
        "enhancer" => Some(("Common", "Common")),
        "fungal elicitor responsive element" => Some(("Environment", "Elicitor")),
        "gibberellin-responsive element" => Some(("Phytohormone", "Gibberellin")),
        "involved in activation of zein gene during endosperm development" => {
            Some(("Tissue", "Endosperm"))
        }
        "involved in activation of zein gene endosperm development" => {
            Some(("Tissue", "Endosperm"))
        }
        "part of gapA in (gapA-CMA1) involved with light responsiveness" => {
            Some(("Environment", "Light"))
        }
        "protein binding site" => Some(("Common", "Common")),
        "cis-acting regulatory element" => Some(("Common", "Common")),
        "cis-acting regulatory element related to meristem specific activation" => {
            Some(("Tissue", "Meristem"))
        }
        "module involved with light responsiveness" => Some(("Environment", "Light")),
        "cis-acting element involved in the abscisic acid responsiveness" => {
            Some(("Phytohormone", "Abscisic acid"))
        }
        "part of a conserved DNA module involved in light responsiveness" => {
            Some(("Environment", "Light"))
        }
        "common cis-acting element in promoter and enhancer regions" => Some(("Common", "Common")),
        "core promoter element around -30 of transcription start" => Some(("Common", "Common")),
        "cis-acting regulatory element involved in light responsiveness" => {
            Some(("Environment", "Light"))
        }
        "light responsive element" => Some(("Environment", "Light")),
        "part of a light responsive element" => Some(("Environment", "Light")),
        _ => None,
    }
}
