import numpy as np
import matplotlib.pyplot as plt
#  Méthode d'intégration numérique 
from scipy.integrate import simpson

#Définit les paramétres de modèle UNIQUAC pour détérminer Les coefficients d’activité
def uniquac_binary(x1, T, r1, r2, q1, q2, a12, a21):
    """
    Calcul des coefficients d’activité avec UNIQUAC binaire

    Paramètres :
    -----------
    x1 : float ou array
        Fraction molaire du constituant 1
    T : float
        Température (K)
    r1, r2 : float
        Paramètres de volume
    q1, q2 : float
        Paramètres de surface
    a12, a21 : float
        Paramètres d’énergie (K)

    Retourne :
    ---------
    gamma1, gamma2 : float ou array
        Coefficients d’activité
    """

    z = 10  # nombre de coordination
    x2 = 1 - x1

    # Fractions de volume
    phi1 = x1 * r1 / (x1 * r1 + x2 * r2)
    phi2 = x2 * r2 / (x1 * r1 + x2 * r2)

    # Fractions de surface
    theta1 = x1 * q1 / (x1 * q1 + x2 * q2)
    theta2 = x2 * q2 / (x1 * q1 + x2 * q2)

    # Paramètres l
    l1 = (z / 2) * (r1 - q1) - (r1 - 1)
    l2 = (z / 2) * (r2 - q2) - (r2 - 1)

    """
    Puisque le terme de coefficient d’activité est constitué de deux
    partie : Partie combinatorielle et partie résiduelle.
    Alors on calcule les deux individuellements puis en fait la somme 
    pour obtenir le terme final. """

    # Partie combinatorielle
    ln_gamma1_comb = (
        np.log(phi1 / x1)
        + (z / 2) * q1 * np.log(theta1 / phi1)
        + l1
        - (phi1 / x1) * (x1 * l1 + x2 * l2)
    )

    ln_gamma2_comb = (
        np.log(phi2 / x2)
        + (z / 2) * q2 * np.log(theta2 / phi2)
        + l2
        - (phi2 / x2) * (x1 * l1 + x2 * l2)
    )

    # Paramètres tau
    tau12 = np.exp(-a12 / T)
    tau21 = np.exp(-a21 / T)

    # Partie résiduelle
    ln_gamma1_res = q1 * (
        1
        - np.log(theta1 + theta2 * tau21)
        - theta1 / (theta1 + theta2 * tau21)
        - theta2 * tau12 / (theta2 + theta1 * tau12)
    )

    ln_gamma2_res = q2 * (
        1
        - np.log(theta2 + theta1 * tau12)
        - theta2 / (theta2 + theta1 * tau12)
        - theta1 * tau21 / (theta1 + theta2 * tau21)
    )

    # Total
    ln_gamma1 = ln_gamma1_comb + ln_gamma1_res
    ln_gamma2 = ln_gamma2_comb + ln_gamma2_res

    gamma1 = np.exp(ln_gamma1)
    gamma2 = np.exp(ln_gamma2)

    return gamma1, gamma2


# ==========================
# Exemple : Acétone (1) – Chloroforme (2) à 50 °C
# ==========================

T = 323.15  # K

# Paramètres structurels
r1, q1 = 2.574, 2.336   # Acétone
r2, q2 = 2.870, 2.410   # Chloroforme

# Paramètres d’énergie (K)
a12 = -52.39
a21 = 340.35

# Calcul
"""
Cette fonction crée un tableau de valeurs espacées uniformément entre deux bornes.
       Syntaxe : np.linspace(début, fin, nombre_de_points)
"""
x1_range = np.linspace(0.001, 0.999, 100)
"""
Au lieu de faire une boucle :
gamma1_vals = []
gamma2_vals = []
for x1 in x1_range:
    g1, g2 = uniquac_binary(x1_range, T, r1, r2, q1, q2, a12, a21)
    gamma1_vals.append(g1)
    gamma2_vals.append(g2)

NumPy le fait automatiquement en une ligne.
"""
gamma1_vals, gamma2_vals = uniquac_binary(
    x1_range, T, r1, r2, q1, q2, a12, a21
)

# Affichage des résultats
     # Titre principal
print("Résultats UNIQUAC pour Acétone (1) – Chloroforme (2) à T = 50 °C")
     #Ligne de séparation
print("=" * 60)
     #En-têtes des colonnes
print(f"{'x_acetone':<12} {'gamma_acetone':<15} {'gamma_chloro':<15}")
     #Ligne de séparation secondaire
print("-" * 60)

for i in [0, 24, 49, 74, 99]:
    #Affichage, alignement, et nombre de chiffre après la virgule
    print(f"{x1_range[i]:<12.3f} {gamma1_vals[i]:<15.4f} {gamma2_vals[i]:<15.4f}")

# Vérification de Gibbs–Duhem
"""
La relation de Gibbs-Duhem vérifier que les coefficients d'activité 
de deux composants dans un mélangene sont pas indépendants - ils sont
liés thermodynamiquement.
Alors on vérifie que le modèle UNIQUAC avec les paramètres donnés
produit des résultats thermodynamiquement cohérents.
"""
area1 = simpson(np.log(gamma1_vals) * x1_range, x1_range)
area2 = simpson(np.log(gamma2_vals) * (1 - x1_range), x1_range)

print("\nVérification Gibbs–Duhem :")
print(f"Aire ln(gamma1) : {area1:.6f}")
print(f"Aire ln(gamma2) : {area2:.6f}")
print(f"Différence : {abs(area1 - area2):.6f} (doit être proche de 0)")

# ==========================
# Graphiques
# ==========================

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# Coefficients d’activité
     #Définit les étiquettes des axes et le titre.
ax1.plot(x1_range, gamma1_vals, 'b-', linewidth=2, label='Acétone')
ax1.plot(x1_range, gamma2_vals, 'r-', linewidth=2, label='Chloroforme')
ax1.axhline(y=1, linestyle='--', alpha=0.3)
ax1.set_xlabel("Fraction molaire acétone, x")
ax1.set_ylabel("Coefficient d’activité")
ax1.set_title("UNIQUAC – Coefficients d’activité", fontweight='bold')
ax1.legend()
ax1.grid(True, alpha=0.3)

# Énergie de Gibbs excédentaire
"""L'énergie de Gibbs excédentaire mesure l'écart entre un mélange
réel et un mélange idéal.
"""
GE_RT = x1_range * (1 - x1_range) * (
    np.log(gamma1_vals) + np.log(gamma2_vals)
)

ax2.plot(x1_range, GE_RT, 'g-', linewidth=2)
ax2.set_xlabel("Fraction molaire acétone, x")
ax2.set_ylabel(r"$G^E / RT$")
ax2.set_title("Énergie de Gibbs excédentaire", fontweight='bold')
ax2.grid(True, alpha=0.3)
ax2.axhline(y=0, linewidth=0.5)

plt.tight_layout()
plt.savefig("uniquac_acetone_chloroforme.png", dpi=300, bbox_inches="tight")
plt.show()
