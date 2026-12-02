
***************
*XIOS FACILITY*
***************


XIOS step by step
*******************


#. Change your jobcomp 
   ::

        if [[ $HOSTNAME == *"datarmor"* ]]; then
        XIOS_ROOT_DIR=/home1/datawork/mcaillau/CROCO/XIOS

#. Get the XML files and the routine send_xios_diags
   ::

        cp /home/datawork-croco/datarmor-only/FORMATION/SRC/croco/XIOS/*.xml .
        cp /home/datawork-croco/datarmor-only/FORMATION/SRC/croco/XIOS/*.xml_full .
        cp /home/datawork-croco/datarmor-only/FORMATION/SRC/croco/XIOS/send_xios_diags.F . 
