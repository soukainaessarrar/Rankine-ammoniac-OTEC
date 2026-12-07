# Cycle de Rankine a l'ammoniac pour OTEC

Ce projet est un calcul Python independant d'un cycle de Rankine a l'ammoniac
destine a une centrale **OTEC** (Ocean Thermal Energy Conversion). Il calcule
les proprietes du cycle a partir des specifications du procede et les compare
aux resultats de reference obtenus avec DWSIM.

Le script utilise principalement CoolProp pour representer l'ammoniac et l'eau
avec des equations d'etat de reference.

## Fonctionnalites

- Calcul des pressions de saturation a 20 °C et 10 °C.
- Calcul des points principaux du cycle d'ammoniac :
  - turbine X-1 avec rendement adiabatique ;
  - condenseur et liquide sature ;
  - pompe PUMP-1 avec rendement donne.
- Calcul des puissances turbine, pompe, nette, ainsi que des bilans thermiques.
- Calcul des temperatures de sortie des eaux de surface et profonde.
- Affichage des resultats sous forme de tableaux lisibles.
- Comparaison en pourcentage avec les valeurs de reference DWSIM.
- Analyse de l'eau profonde pour expliquer l'ecart eventuel avec DWSIM.
- Support optionnel du modele Peng-Robinson via la bibliotheque `thermo`.

## Prerequis

- Python 3
- CoolProp

Installation principale :

```powershell
py -m pip install CoolProp
```

Calcul optionnel avec Peng-Robinson :

```powershell
py -m pip install thermo
```

## Lancement

Depuis le dossier du projet :

```powershell
py python.otec.py
```

## Donnees utilisees

Le script reprend les specifications suivantes :

| Parametre | Valeur |
|---|---:|
| Debit d'ammoniac | 1 kg/s |
| Temperature chaude | 20 °C |
| Temperature froide | 10 °C |
| Rendement de la turbine | 75 % |
| Rendement de la pompe | 75 % |
| Debit de l'eau de surface | 180,7714591 kg/s |
| Temperature de l'eau de surface | 25 °C |
| Debit de l'eau profonde | 35,3563789 kg/s |
| Temperature de l'eau profonde | 5 °C |

Les resultats DWSIM sont conserves dans le script pour servir de reference
de comparaison. Ils ne sont pas utilises comme donnees d'entree du calcul.

## Contenu affiche

Le programme affiche notamment :

- les specifications du cycle ;
- les pressions de saturation calculees ;
- les proprietes du cycle d'ammoniac ;
- les proprietes des flux d'eau ;
- les ecarts entre Python et DWSIM ;
- les puissances, chaleurs echangees et rendements ;
- les resultats Peng-Robinson lorsqu'ils sont disponibles ;
- la conclusion relative a la coherence des resultats.
