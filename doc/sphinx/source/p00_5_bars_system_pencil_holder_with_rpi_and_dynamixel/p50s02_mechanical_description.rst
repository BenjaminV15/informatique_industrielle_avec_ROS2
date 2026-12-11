
.. _mechanical_description:

########################################################
Description mécanique de la plateforme système 5 barres
########################################################

.. géométrie du système 5 barres
.. cinématique du système 5 barres
.. dynamique du système 5 barres


.. figure:: resources/img/schema_cinematique.svg
   :align: center

Démarche d'obtention du MGI (pantographe 5 barres)
----------------------------------------------------

Pour établir le Modèle Géométrique Inverse (MGI) du mécanisme à 5 barres articulées en :math:`A_1(0, 0)` et :math:`A_5(l_0, 0)` (avec :math:`l_0 = 137{,}98\text{ mm}`, :math:`l_1 = 80\text{ mm}`, :math:`l_2 = 157\text{ mm}`, :math:`l_3 = 147\text{ mm}` et :math:`l_4 = 79\text{ mm}`), nous avons décomposé la géométrie en chaînes cinématiques et résolu les équations de fermeture analytiquement à l'aide de la tangente de l'arc moitié[cite: 22].

* **Prise en compte du décalage du stylo :** Le support de stylo :math:`P` étant solidaire de la barre :math:`A_2 A_3` (avec les décalages locaux :math:`dx = -16\text{ mm}` et :math:`dy = 21\text{ mm}`), nous avons modélisé le triangle rigide :math:`(A_2, A_3, P)` qui tourne avec la barre :math:`l_2`[cite: 22]. On en déduit la distance effective :math:`L = \sqrt{(l_2 + dx)^2 + dy^2}` et l'angle interne :math:`\beta = \operatorname{atan2}(dy, l_2 + dx)` pour relier la position cible :math:`(x_P, y_P)` aux articulations voisines.
* **Résolution sur la chaîne gauche :** À partir de l'articulation active :math:`A_1` et de la position du stylo :math:`P`, l'équation de fermeture géométrique est mise sous forme trigonométrique puis résolue par substitution de tangente de l'arc moitié (:math:`t = \tan(q_1 / 2)`), ce qui fournit deux racines candidates :math:`q_{1,+}` et :math:`q_{1,-}`[cite: 22]. Pour chaque branche, on calcule la position de :math:`A_2`, l'orientation de la barre :math:`A_2 A_3`, puis la position de l'articulation passive :math:`A_3`.
* **Résolution sur la chaîne droite :** Pour chaque position de :math:`A_3` obtenue précédemment, on écrit la fermeture de la chaîne :math:`A_5 \to A_4 \to A_3` depuis :math:`A_5(l_0, 0)` et on applique la même méthode de l'arc moitié pour obtenir deux solutions :math:`q_{4,+}` et :math:`q_{4,-}`, soit jusqu'à **4 configurations** :math:`(q_{1,\pm}, q_{4,\pm})`[cite: 22].
* **Normalisation, validation et sélection :** Tous les angles sont normalisés dans :math:`[-\pi, \pi]` via ``atan2(sin(q), cos(q))`` et contrôlés en réinjectant les solutions dans le MGD. Enfin, la configuration retenue correspond au montage physique initial.


.. code-block:: matlab

   function [solutions, q_schema, valide] = MGI_pantographe_2(xP, yP, l0, l1, l2, l3, l4, dx, dy)
   % MGI_PANTOGRAPHE Calcule le MGI exact du pantographe 5 barres avec décalage tournant du stylo.
   %
   % Entrées :
   %   xP, yP : Coordonnées cibles de la pointe du stylo P dans R0 (en mm)
   %   l0..l4 : Longueurs des barres (en mm)
   %   dx, dy : Décalage du stylo dans le repère de la barre A2->A3 (dx = -16 mm, dy = 21 mm)
   %
   % Sorties :
   %   solutions : Matrice 4x2 des couples [q1, q4] normalisés dans [-pi, pi] (en rad)
   %   q_schema  : Couple nominal [q1, q4] correspondant au montage du schéma
   %   valide    : Booléen indiquant si au moins une configuration est atteignable

       if nargin < 3
           l0 = 137.98;
           l1 = 80;
           l2 = 157;
           l3 = 147;
           l4 = 79;
       end
       if nargin < 8
           dx = -16;
           dy = 21;
       end

       % 1. Géométrie fixe du triangle rigide (A2, A3, P)
       L = hypot(l2 + dx, dy);       % Distance fixe A2 -> P (~142.55 mm)
       beta = atan2(dy, l2 + dx);    % Angle de A2->P par rapport à A2->A3

       % 2. Chaîne gauche (A1 -> A2 -> P) : calcul de q1
       A1 = 2 * l1 * xP;
       B1 = 2 * l1 * yP;
       C1 = xP^2 + yP^2 + l1^2 - L^2;
       delta1 = A1^2 + B1^2 - C1^2;

       if delta1 < 0
           warning('Point P(%.2f, %.2f) hors de portée de la chaîne gauche.', xP, yP);
           solutions = NaN(4, 2);
           q_schema  = [NaN, NaN];
           valide    = false;
           return;
       end

       q1_vals = [
           atan2(sin(2 * atan2(B1 + sqrt(delta1), C1 + A1)), cos(2 * atan2(B1 + sqrt(delta1), C1 + A1))); % q1_plus
           atan2(sin(2 * atan2(B1 - sqrt(delta1), C1 + A1)), cos(2 * atan2(B1 - sqrt(delta1), C1 + A1)))  % q1_moins
       ];

       solutions = NaN(4, 2);

       % 3. Pour chaque solution q1 (plus et moins), on déduit A2, A3, puis q4
       for k = 1:2
           q1 = q1_vals(k);

           % Position de A2
           x2 = l1 * cos(q1);
           y2 = l1 * sin(q1);

           % Direction A2->P tournée de -beta = direction A2->A3 (angle q2)
           angle_A2P = atan2(yP - y2, xP - x2);
           q2 = angle_A2P - beta;

           % Position réelle de l'articulation A3
           x3 = x2 + l2 * cos(q2);
           y3 = y2 + l2 * sin(q2);

           % Chaîne droite (A5 -> A4 -> A3) : calcul de q4
           A2 = 2 * l4 * (x3 - l0);
           B2 = 2 * l4 * y3;
           C2 = (x3 - l0)^2 + y3^2 + l4^2 - l3^2;
           delta2 = A2^2 + B2^2 - C2^2;

           if delta2 >= 0
               q4_plus  = 2 * atan2(B2 + sqrt(delta2), C2 + A2);
               q4_moins = 2 * atan2(B2 - sqrt(delta2), C2 + A2);

               % Normalisation entre -pi et pi (-180° et 180°)
               q4_plus  = atan2(sin(q4_plus),  cos(q4_plus));
               q4_moins = atan2(sin(q4_moins), cos(q4_moins));

               % Stockage : pour k=1 (q1+), ligne 1 = (q1+, q4-) [schéma], ligne 2 = (q1+, q4+)
               %            pour k=2 (q1-), ligne 3 = (q1-, q4-), ligne 4 = (q1-, q4+)
               idx = 2*(k - 1) + 1;
               solutions(idx, :)     = [q1, q4_moins];
               solutions(idx + 1, :) = [q1, q4_plus];
           end
       end

       q_schema = solutions(1, :);
       valide   = any(~isnan(solutions(:, 1)));
   end